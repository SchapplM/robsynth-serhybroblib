% Rufe alle Matlab-Funktionen einmal auf und prüfe damit die Korrektheit
% der mex-Funktionen. Automatische Neu-Erzeugung, falls Syntax-Fehler.
% Dieses Skript ist dann nützlich, wenn die Schnittstellen im Robotik-Repo
% geändert wurden und noch mex-Dateien vorliegen, die mit der alten Version
% kompiliert wurden. Es werden auch die zugrunde liegenden m-Dateien geprüft.

% Moritz Schappler, moritz.schappler@imes.uni-hannover.de, 2021-11
% (C) Institut für Mechatronische Systeme, Leibniz Universität Hannover

clc
clear

repopath=fileparts(which('hybroblib_path_init.m'));
% Stelle Liste aller Roboter zusammen
Names = {};
roblist = dir(fullfile(repopath, 'systems'));
for i = 1:length(roblist)
  if roblist(i).isdir == 0, continue; end
  if roblist(i).name(1) == '.', continue; end
  mfcndirlist = dir(fullfile(repopath, 'systems', roblist(i).name, 'matlabfcn_*'));
  for j = 1:length(mfcndirlist)
    mdlext = mfcndirlist(j).name(11+length(roblist(i).name):end);
    if strcmp(mdlext, 'IC'), continue; end % Hierfür keine Template-Funktionen definiert
    Names = [Names; {roblist(i).name, mdlext}]; %#ok<AGROW>
  end
end
% Gehe alle Roboter durch und prüfe die Dateien
for i = 1:size(Names,1)
  Name = Names{i,1};
  % Debug:
%   if ~contains(Name, 'hybBK'), continue; end
  mdlsuffix_i = Names{i,2};
  if strcmp(mdlsuffix_i, 'OL'), continue; end % Open-Loop ist kein hybrides System und wird hier nicht betrachtet
  robopath=fullfile(repopath, 'systems', Name);
  tpl_dir = fullfile(robopath, sprintf('tplfcn_%s%s', Name, mdlsuffix_i)); 
  mexfilelist = dir(fullfile(tpl_dir, '*_mex.mex*'));
  mfilelist = dir(fullfile(tpl_dir, '*.m'));
  filelist = [mfilelist;mexfilelist];
  if isempty(filelist)
    % Nichts zu prüfen. Es gibt keine mex-Dateien
    continue
  end
  fprintf('Roboter %d/%d (%s) (%d mex-Dateien und %d m-Dateien liegen in tpl-Ordner %s)\n', ...
    i, size(Names,1), Name, length(mexfilelist), length(mfilelist), tpl_dir)
  % Initialisiere Matlab-Klasse und setze auf Nutzung von M-Funktionen
  % Suche Modellnamen aus Datenbank und nehme den ersten
  pardat = fullfile(robopath, 'models.csv');
  if ~exist(pardat, 'file')
    warning('Parameterdatei zu %s existiert nicht: %s', Name, pardat);
    RH = hybroblib_create_robot_class(Name, mdlsuffix_i);
    % Zufallswerte für Parameter setzen. Sonst kommen NaN-Fehler und
    % überdecken die Syntax-Fehler
    RH.gen_testsettings(true, true);
  else
    partab = readtable(pardat, 'VariableNamingRule', 'preserve' );
    if any(strcmp(partab.Properties.VariableNames, 'Name/lfdNr'))
      mdlname = partab.('Name/lfdNr'){1};
    else
      warning('Tabelle hat unerwartetes Format');
      mdlname = '';
    end
    RH = hybroblib_create_robot_class(Name, mdlsuffix_i, mdlname);
  end
  
  % Gehe alle m- und mex-Dateien durch, die da sind. Fange mit m an.
  % Dadurch werden die Vorlagen-Funktionen meistens schon neu generiert.
  RH.fill_fcn_handles(false, false); RH_mex_status = false;
  for kk = 1:length(filelist)
    if contains(filelist(kk).name, '_mex')
      % Prüfe ab jetzt die mex-Dateien. Die m-Dateien sind fertig.
      if RH_mex_status == false
        RH.fill_fcn_handles(true, false);
        RH_mex_status = true;
      end
    end
    for retryiter = 1:3 % mehrfache Neuversuche zur Fehlerkorrektur
      recompile = false;
      % Eingabewerte für Beispiel-Aufrufe generieren
      n = 2;
      Q_rand = repmat(RH.qlim(:,1),1,n) + rand(RH.NQJ,n) .* ...
        (repmat(RH.qlim(:,2) - RH.qlim(:,1),1,n));
      
      % Einzelne Fälle für die mex-Dateien durchgehen und jeweils
      % Dummy-Aufruf der Funktionen, um Syntax-Fehler aufzudecken.
      if contains(filelist(kk).name, 'invkin_eulangresidual')
        try
          % Führe die Funktion aus
          % Gebe mehr als einen Startwert vor (neue Schnittstelle seit 2021-06)
          [~,~,~,Stats] = RH.invkin2(eye(3,4), Q_rand);
          % Prüfe, ob neue Ausgabe (seit 2021-06) da ist.
          tmp = Stats.coll;
          % Prüfe, ob Versionsausgabe existiert, und ob der Wert passt
          if Stats.version < 1 % hier wird die aktuelle Version eingetragen
            error('Version der Datei ist zu alt (%d).', Stats.version);
          end
          % Prüfe, ob Korrektur von Fehler bei Kollisionsprüfung da ist
          % Behoben ca. 2021-07; max/min mit Eingabe variabler Länge
          s = struct('avoid_collision_finish', true);
          [~,~,~,Stats] = RH.invkin2(eye(3,4), rand(RH.NQJ,3), s);
        catch err
          if ~strcmp(err.identifier, 'roboticstoolbox:r2eul:inputassert') && ...
             ~strcmp(err.identifier, 'MATLAB:svd:matrixWithNaNInf') && ...
             ~strcmp(err.identifier, 'Coder:toolbox:ElFunDomainError') && ...
             ~strcmp(err.identifier, 'MATLAB:atan2:complexArgument')
            % Ein Fehler tritt auch auf, wenn die kinematischen ZB verletzt
            % werden. Ist erwartbar.
            recompile = true;
          end
        end
      end
      if contains(filelist(kk).name, 'invkin_traj')
        try
          % Führe die Funktion aus
         [~, ~, ~, ~, ~, Stats] = ...
           RH.invkin2_traj(zeros(2,6), zeros(2,6), zeros(2,6), [0;1], zeros(RH.NQJ,1));
          % Prüfe, ob Versionsausgabe existiert, und ob der Wert passt
          if Stats.version < 1 % hier wird die aktuelle Version eingetragen
            error('Version der Datei ist zu alt (%d).', Stats.version);
          end
        catch err
          if ~strcmp(err.identifier, 'roboticstoolbox:r2eul:inputassert') && ...
             ~strcmp(err.identifier, 'MATLAB:svd:matrixWithNaNInf') && ...
             ~strcmp(err.identifier, 'Coder:toolbox:ElFunDomainError') && ...
             ~strcmp(err.identifier, 'MATLAB:atan2:complexArgument')
            recompile = true;
          end
        end
      end
      % Falls ein Fehler vorliegt, wird neu kompiliert oder generiert.
      if recompile
        warning('Fehler beim Aufruf von Funktion %s. Fehler: %s', ...
          filelist(kk).name, err.message);
        if retryiter == 2
          warning('Zweiter Versuch ohne Erfolg. Voraussichtlich sind die Vorlagen-Funktionen veraltet');
          hybroblib_create_template_functions(Names(i,1:2), false, false);
        elseif retryiter == 3
          error('Auch beim dritten Versuch kein Erfolg');
        end
        if contains(filelist(kk).name, '_mex')
          % Mex-Dateien werden neu kompiliert. m-Dateien nicht.
          [~,mexbasename] = fileparts(filelist(kk).name);
          matlabfcn2mex({mexbasename(1:end-4)}); % ohne "_mex"
        end
      else
        % Alles funktioniert. Keine Neuversuche notwendig.
        if retryiter > 1
          fprintf('Datei %s wurde korrigiert\n', filelist(kk).name);
        end
        break
      end % recompile
    end % retryiter
  end % kk (Mex-Dateien)
end % ii (Roboter)
