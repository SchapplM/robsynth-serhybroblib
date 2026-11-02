% Rufe alle Matlab-Funktionen einmal auf und prüfe damit die Korrektheit
% der mex-Funktionen. Automatische Neu-Erzeugung, falls Syntax-Fehler.
% Dieses Skript ist dann nützlich, wenn die Schnittstellen im Robotik-Repo
% geändert wurden und noch mex-Dateien vorliegen, die mit der alten Version
% kompiliert wurden. Es werden auch die zugrunde liegenden m-Dateien geprüft.

% Moritz Schappler, moritz.schappler@imes.uni-hannover.de, 2021-11
% (C) Institut für Mechatronische Systeme, Leibniz Universität Hannover

clc
clear

% The check is hybroblib_update_template_functions. It takes the reference
% version from the template file, where this script used to compare against a
% hard-coded number that was never raised: an outdated file passed the check.
hybroblib_update_template_functions({}, 1);
