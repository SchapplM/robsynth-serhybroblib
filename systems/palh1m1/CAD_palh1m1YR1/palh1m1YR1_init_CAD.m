% Add the CAD model of the Yaskawa MPL800 II to the robot class
%
% The STL files are in the repository robmdlbib-cad (Yaskawa/MPL800),
% converted from the manufacturer's STEP model (source and conversion in
% the README there). They keep the frame of that model: mm, home pose,
% x lateral, y up, z forward. The parameters palh1m1YR1 are fitted to the
% pivot axes of the same model, so that all body frames at qJ = 0 lie on
% the pivots of the CAD parts (upper arm vertical, forearm horizontal).
%
% Also used for palh1m2YR1 (palh1m2YR1_init_CAD.m): palh1m2 has the same
% open tree and body frames as palh1m1 (codegen/robot_env_*OL).
%
% Input:
% RS
%   Instance of the robot class SerRob for palh1m1 or palh1m2 with the
%   parameters palh1m1YR1 or palh1m2YR1 (hybroblib_create_robot_class)
% Name
%   Name of the model (e.g. palh1m1TE); not used
% RobName
%   Name of the parameter set (palh1m1YR1 or palh1m2YR1), for messages
%
% Output:
% RS
%   Robot class with the STL files added (RS.CADstruct)
%
% See also: hybroblib_create_robot_class.m, palh1m1_CAD_test.m

% Moritz Schappler, moritz.schappler@imes.uni-hannover.de, 2026-11
% (C) Institut für Mechatronische Systeme, Leibniz Universität Hannover

function RS = palh1m1YR1_init_CAD(RS, ~, RobName)
repopath = fileparts(which('robmdlbib_cad_path_init.m'));
if isempty(repopath)
  warning(['Repository robmdlbib-cad is not on the MATLAB path. ', ...
    'No CAD model for %s.'], RobName);
  return
end
CAD_basepath = fullfile(repopath, 'Yaskawa', 'MPL800');
if ~exist(fullfile(CAD_basepath, 'MPL800II_S_AXIS.stl'), 'file')
  warning(['STL files of the MPL800 II not found in %s. Branch ', ...
    'YaskawaMPL800 of robmdlbib-cad checked out?'], CAD_basepath);
  return
end
if RS.NQJ ~= 4
  % The home pose is only known in the four actuated joint coordinates
  warning('CAD model of %s only for the models TE, DE1, DE2', RobName);
  return
end
% STL file (part name in the STEP model) and body of the model (0 = base).
% The balancer (BALANCER-A/B) is no body of the kinematic model and is
% left out.
CAD_parts = { ...
  'BASE_AXIS', 0; ... % base
  'S_AXIS',    1; ... % rotating column
  'L_AXIS',    2; ... % upper arm A-B
  'U_AXIS',    3; ... % forearm B-G
  'WRIST',     4; ... % wrist G-H, kept horizontal by E-P
  'T_AXIS',    5; ... % flange
  'LINK-C',    6; ... % rear bar D-C
  'LINK-D',    7; ... % triangle B-C-E
  'LINK-B',    8; ... % crank A-M of the forearm drive
  'LINK-A',    9; ... % drive bar M-L
  'LINK-E',   10};    % upper bar E-P
color_base = [0.3, 0.3, 0.3];
color_links = [0.0, 0.37, 0.69];
% CAD frame in the base frame: x = z_CAD, y = x_CAD, z = y_CAD (m)
T_0_CAD = [[0 0 1; 1 0 0; 0 1 0], zeros(3,1); 0 0 0 1];
Tc_0 = RS.fkine(zeros(4,1)); % home pose of the CAD model
for i = 1:size(CAD_parts,1)
  b = CAD_parts{i,2};
  if b == 0, color = color_base;
  else,      color = color_links; end
  stlfile = fullfile(CAD_basepath, ['MPL800II_', CAD_parts{i,1}, '.stl']);
  RS.CAD_add(stlfile, b, invtr(Tc_0(:,:,b+1))*T_0_CAD, 1e-3, color);
end
