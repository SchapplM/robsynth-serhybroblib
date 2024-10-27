% Gebe Tabelle über alle im Repo enthaltenen Robotermodelle aus
% Die Daten werden aus systems/list.csv geholt.
% 
% Felder:
% Name: Entspricht den Unterordnern bei systems: bspw. "palh3m2"
% ModelExt: Bezeichnung des Modells, bspw. "TE"
% ActType: Art der Aktuierung: "R", wenn es nur Drehantriebe sind
% EEFG0: Endeffektor-FG bzgl. Basis-KS (analog zu Seriellroboter-Datenbank)
% 
% Moritz Schappler, schappler@imes.uni-hannover.de, 2024-10
% (C) Institut für Mechatronische Systeme, Leibniz Universität Hannover

function HRDB = hybroblib_systems_list()

% Zusammenfassungsdatei laden (doppelte Überschriftszeile beachten)
hrpath = fileparts(which('hybroblib_path_init.m'));
HRDB_tmp = readtable(fullfile(hrpath, 'systems', 'list.csv'), 'Delimiter',';', 'NumHeaderLines', 1);
HRDB_headers = readtable(fullfile(hrpath, 'systems', 'list.csv'), 'Delimiter',';', 'PreserveVariableNames', ...
    true, 'ReadVariableNames', true);
varnames = HRDB_headers.Properties.VariableNames;
varnames(5:end) = HRDB_tmp.Properties.VariableNames(5:end);
HRDB_tmp.Properties.VariableNames = varnames;
% Neue Zusammenfassung erstellen und zurückgeben
vn = {'Name', 'ModelExt', 'ActType', 'EELink', 'EEFG0'};
HRDB_cell = cell(size(HRDB_tmp,1),5);
HRDB_cell(:,1) = HRDB_tmp.Name;
HRDB_cell(:,2) = HRDB_tmp.Modellierung;
HRDB_cell(:,3) = HRDB_tmp.ActType;
for i = 1:size(HRDB_tmp,1)
  HRDB_cell{i,4} = HRDB_tmp.EELink(i);
  HRDB_cell{i,5} = [HRDB_tmp.vx0(i), HRDB_tmp.vy0(i), HRDB_tmp.vz0(i), ...
                    HRDB_tmp.wx0(i), HRDB_tmp.wy0(i), HRDB_tmp.wz0(i)];
end
HRDB  = cell2table(HRDB_cell, 'VariableNames', vn);
