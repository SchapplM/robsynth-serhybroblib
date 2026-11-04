% Check the template functions of a hybrid robot model and update them if
% they are outdated.
%
% Input:
% Names [nx2 cell] or [nx1 cell]
%   Cell array with the names of the `n` robot models to check.
%   Column 1: name of the system (palh1, fourbar1, ...)
%   Column 2: modelling method (DE, TE, ...)
%   With one column only, all modelling methods of that system are taken.
%   Optional: if not given, all models are checked.
% verbosity
%   Amount of text output (0=off, 1=progress)
% ignore_mex
%   If true, the mex files are ignored and only m functions are updated.
%   Default: false
%
% Examples:
% hybroblib_update_template_functions({'palh3m2', 'TE'}, 1);
% hybroblib_update_template_functions([{'palh3m2','TE'};{'palh1m2','TE'}]);
% hybroblib_update_template_functions({'palh3m2'}, 1); % all of palh3m2
%
% See also: serroblib_update_template_functions.m,
% hybroblib_create_template_functions.m

% Moritz Schappler, moritz.schappler@imes.uni-hannover.de, 2026-10
% (C) Institut für Mechatronische Systeme, Leibniz Universität Hannover

function hybroblib_update_template_functions(Names, verbosity, ignore_mex)
orig_state = warning('off', 'all'); % suppress warnings temporarily
%% Check the input
repopath = fileparts(which('hybroblib_path_init.m'));
if nargin < 1 || isempty(Names)
  Names = expand_model_variants(repopath, {}); % all systems
elseif size(Names,2) == 1
  Names = expand_model_variants(repopath, Names); % all variants of these
elseif size(Names,2) ~= 2
  error('A cell array with one or two columns has to be given');
end
if nargin < 2
  verbosity = 0;
end
if nargin < 3
  ignore_mex = false;
end
%% Determine the current version of each template function
% The generated functions return their own version in Stats.version. The
% version of the template they came from is the reference for it.
tplfilelist = {'robot_invkin_eulangresidual.m.template', 'robot_invkin_traj.m.template'};
fileversions = struct('robot_invkin_eulangresidual', 0, 'robot_invkin_traj', 0);
kinematics_dir = fullfile(fileparts(which('robotics_toolbox_path_init.m')), ...
  'kinematics');
for i = 1:length(tplfilelist)
  [tokens,~] = regexp(fileread(fullfile(kinematics_dir, tplfilelist{i})), ...
    '''version'', (\d+)', 'tokens', 'match');
  key = tplfilelist{i}(1:end-11); % remove the .m.template extension
  fileversions.(key) = str2double(tokens{1}{1});
end
%% Go through all files and check their version
for i = 1:size(Names,1)
  Name = Names{i,1};
  mdlsuffix_i = Names{i,2};
  if strcmp(mdlsuffix_i, 'OL'), continue; end % not a hybrid system
  robopath = fullfile(repopath, 'systems', Name);
  tpl_dir = fullfile(robopath, sprintf('tplfcn_%s%s', Name, mdlsuffix_i));
  mexfilelist = dir(fullfile(tpl_dir, '*_mex.mex*'));
  mfilelist = dir(fullfile(tpl_dir, '*.m'));
  if ignore_mex
    filelist = mfilelist;
  else
    filelist = [mfilelist;mexfilelist];
  end
  if isempty(filelist)
    continue % nothing to check, there are no files
  end
  if verbosity
    fprintf(['Check robot %d/%d (%s%s) (%d mex files and %d m files are ', ...
      'in the tpl folder %s)\n'], i, size(Names,1), Name, mdlsuffix_i, ...
      length(mexfilelist), length(mfilelist), tpl_dir);
  end
  % A file deleted by hand is not in the list above, so none of the probes
  % would ask for it. Compare against the templates instead and let
  % create_template_functions fill only what is missing.
  if any_file_missing(repopath, tpl_dir, Name, mdlsuffix_i)
    if verbosity
      fprintf('%s%s: a generated file is missing, creating it\n', Name, ...
        mdlsuffix_i);
    end
    hybroblib_create_template_functions({Name, mdlsuffix_i}, true, false);
  end
  %% Initialise the Matlab class and switch it to the m functions
  % Hybrid robots are not computable for arbitrary dimensions (kinematic
  % constraints), so a stored model's parameters are used if available.
  pardat = fullfile(robopath, 'models.csv');
  mdlname = '';
  if exist(pardat, 'file')
    partab = readtable(pardat, 'VariableNamingRule', 'preserve');
    if any(strcmp(partab.Properties.VariableNames, 'Name/lfdNr'))
      mdlname = partab.('Name/lfdNr'){1};
    end
  end
  try
    RH = hybroblib_create_robot_class(Name, mdlsuffix_i, mdlname);
  catch err
    % A model whose symbolic code was never generated completely cannot be
    % initialised, and then has no template functions to update either
    warning('%s%s could not be initialised: %s', Name, mdlsuffix_i, ...
      err.message);
    continue
  end
  if isempty(mdlname)
    % Random parameter values, otherwise NaN errors mask the syntax errors
    RH.gen_testsettings(true, true);
  end
  % Go through all existing m and mex files, starting with the m files.
  % That already regenerates the template functions in most cases.
  RH.fill_fcn_handles(false, false); RH_mex_status = false;
  for kk = 1:length(filelist)
    if contains(filelist(kk).name, '_mex')
      % From here on the mex files are checked, the m files are done
      if RH_mex_status == false
        RH.fill_fcn_handles(true, false);
        RH_mex_status = true;
      end
    end
    for retryiter = 1:3 % several retries to correct the error
      recompile = false;
      % Dummy call of the functions, to reveal syntax errors and an
      % outdated interface.
      Q_rand = repmat(RH.qlim(:,1),1,2) + rand(RH.NQJ,2) .* ...
        repmat(RH.qlim(:,2) - RH.qlim(:,1),1,2);
      if contains(filelist(kk).name, 'invkin_eulangresidual')
        try
          s = struct('n_max', 1, 'retry_limit', -1); % no iteration
          [~,~,~,Stats] = RH.invkin2(eye(3,4), Q_rand, s);
          if Stats.version < fileversions.robot_invkin_eulangresidual
            error('Version of the file is too old (%d). Current: %d', ...
              Stats.version, fileversions.robot_invkin_eulangresidual);
          end
        catch err
          if ~expected_numeric_error(err)
            % An error also occurs when the kinematic constraints are
            % violated, which is expected.
            recompile = true;
          end
        end
      end
      if contains(filelist(kk).name, 'invkin_traj')
        try
          [~, ~, ~, ~, ~, Stats] = RH.invkin2_traj(zeros(2,6), zeros(2,6), ...
            zeros(2,6), [0;1], Q_rand(:,1));
          if Stats.version < fileversions.robot_invkin_traj
            error('Version of the file is too old (%d). Current: %d', ...
              Stats.version, fileversions.robot_invkin_traj);
          end
        catch err
          if ~expected_numeric_error(err)
            recompile = true;
          end
        end
      end
      % On an error, recompile or regenerate
      if recompile
        if verbosity
          fprintf('Error when calling function %s. Error: %s\n', ...
            filelist(kk).name, err.message);
        end
        if retryiter == 2
          if verbosity
            fprintf(['Second attempt without success. The template ', ...
              'functions are probably outdated\n']);
          end
          hybroblib_create_template_functions(Names(i,1:2), false, false);
        elseif retryiter == 3
          warning(orig_state);
          error('No success even on the third attempt for %s', ...
            filelist(kk).name);
        end
        if contains(filelist(kk).name, '_mex')
          % Only the mex files are recompiled, the m files are not
          [~,mexbasename] = fileparts(filelist(kk).name);
          matlabfcn2mex({mexbasename(1:end-4)}); % without "_mex"
        end
      else
        % Everything works, no retry necessary
        if retryiter > 1 && verbosity
          fprintf('File %s was corrected\n', filelist(kk).name);
        end
        break
      end % recompile
    end % retryiter
  end % kk (files)
end % i (robot models)
warning(orig_state);
end

function tf = any_file_missing(repopath, tpl_dir, Name, mdlsuffix)
% True if a template has no generated counterpart in the tpl folder. A
% template that cannot be generated for this model is deleted again by
% create_template_functions, so such a model is checked on every call.
tf = false;
tpllist = dir(fullfile(repopath, 'template_functions', '*.template'));
for i = 1:length(tpllist)
  fcnname = strrep(tpllist(i).name(7:end), '.template', ''); % no robot_, no ext
  if ~exist(fullfile(tpl_dir, [Name, mdlsuffix, '_', fcnname]), 'file')
    tf = true;
    return
  end
end
end

function Names = expand_model_variants(repopath, systems)
% List the modelling methods of the given systems as an nx2 cell array, or
% those of every system if none are given. The folder name has to start with
% "matlabfcn_" and the system name: a system folder may hold the functions of
% a differently named model (systems/fourbarpris5_2loops), which does not
% belong to it. IC is left out, it has no template functions.
if isempty(systems)
  systems = {};
  roblist = dir(fullfile(repopath, 'systems'));
  for i = 1:length(roblist)
    if roblist(i).isdir == 0, continue; end
    if roblist(i).name(1) == '.', continue; end
    systems = [systems; {roblist(i).name}]; %#ok<AGROW>
  end
end
Names = {};
for i = 1:length(systems)
  sysdir = fullfile(repopath, 'systems', systems{i});
  mfcndirlist = dir(fullfile(sysdir, ['matlabfcn_', systems{i}, '*']));
  for j = 1:length(mfcndirlist)
    if mfcndirlist(j).isdir == 0, continue; end
    mdlext = mfcndirlist(j).name(11+length(systems{i}):end);
    if strcmp(mdlext, 'IC'), continue; end
    Names = [Names; {systems{i}, mdlext}]; %#ok<AGROW>
  end
end
end

function tf = expected_numeric_error(err)
% Errors that the kinematics raises for random dimensions or joint angles.
% They say nothing about the version and must not trigger a rebuild.
tf = any(strcmp(err.identifier, {'roboticstoolbox:r2eul:inputassert', ...
  'MATLAB:svd:matrixWithNaNInf', 'Coder:toolbox:ElFunDomainError', ...
  'MATLAB:atan2:complexArgument'}));
end
