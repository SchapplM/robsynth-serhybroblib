% Add the CAD model of the Yaskawa MPL800 II to the robot class
%
% palh1m2 has the same open tree and body frames as palh1m1
% (codegen/robot_env_*OL), and palh1m2YR1 the same values as palh1m1YR1,
% so the CAD model of palh1m1YR1 is used unchanged.
%
% Input and output: see palh1m1YR1_init_CAD.m
%
% See also: hybroblib_create_robot_class.m, palh1m2_CAD_test.m

% Moritz Schappler, moritz.schappler@imes.uni-hannover.de, 2026-11
% (C) Institut für Mechatronische Systeme, Leibniz Universität Hannover

function RS = palh1m2YR1_init_CAD(RS, Name, RobName)
systemspath = fileparts(fileparts(fileparts(mfilename('fullpath'))));
p = fullfile(systemspath, 'palh1m1', 'CAD_palh1m1YR1');
addpath(p);
RS = palh1m1YR1_init_CAD(RS, Name, RobName);
rmpath(p);
