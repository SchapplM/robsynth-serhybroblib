% Test of the CAD model of the Yaskawa MPL800 II for palh1m2YR1
%
% The CAD parts have to take the same poses as for palh1m1YR1, whose CAD
% model is checked visually in palh1m1_CAD_test.m. Compared for the
% models TE, DE1 and DE2 in random poses. Needs the repository
% robmdlbib-cad (branch YaskawaMPL800) on the MATLAB path. Nothing is
% saved.

% Moritz Schappler, moritz.schappler@imes.uni-hannover.de, 2026-11
% (C) Institut für Mechatronische Systeme, Leibniz Universität Hannover

clear
clc

if isempty(which('robmdlbib_cad_path_init.m'))
  error('Repository robmdlbib-cad is not on the MATLAB path');
end
RS_m1 = hybroblib_create_robot_class('palh1m1', 'TE', 'palh1m1YR1');
C1 = RS_m1.CADstruct;
if isempty(C1)
  error('CAD model of palh1m1YR1 not loaded');
end
n_poses = 200;
methods = {'TE', 'DE1', 'DE2'};
for i_mdl = 1:length(methods)
  RS_m2 = hybroblib_create_robot_class('palh1m2', methods{i_mdl}, ...
    'palh1m2YR1');
  C2 = RS_m2.CADstruct;
  if isempty(C2) || ~isequal(C1.link, C2.link) || ...
      ~isequal(C1.filepath, C2.filepath)
    error('CAD model of palh1m2YR1 (%s) not as for palh1m1YR1', ...
      methods{i_mdl});
  end
  rng(0);
  e_max = 0;
  for i = 1:n_poses
    % Only where palh1m1 stays on the assembly mode of the real robot:
    % - absolute forearm angle qJ2+qJ3 within the U range of the data
    %   sheet (-120 ... 15.5 deg; see palh1m1_CAD_test.m);
    % - relative forearm angle qJ3 within -80 ... 90 deg. The forearm
    %   drive A-B-L-M folds at qJ3 = -85 and 95 deg (crank A-M collinear
    %   with the upper arm). Beyond, palh1m1 continues on the crossed
    %   branch, palh1m2 on the parallelogram.
    while true
      qJ = RS_m1.qlim(:,1) + rand(4,1).*diff(RS_m1.qlim,[],2);
      U = (qJ(2) + qJ(3))*180/pi;
      if U >= -120 && U <= 15.5 && abs(qJ(3)*180/pi - 5) <= 85
        break
      end
    end
    Tc1 = RS_m1.fkine(qJ);
    Tc2 = RS_m2.fkine(qJ);
    for k = 1:length(C1.link)
      T1 = Tc1(:,:,C1.link(k)+1) * C1.T_body_visual(:,:,k);
      T2 = Tc2(:,:,C2.link(k)+1) * C2.T_body_visual(:,:,k);
      e = abs(T1(:) - T2(:)); % translation in m
      if any(isnan(e))
        error('NaN in the pose of a CAD part (%s, pose %d)', ...
          methods{i_mdl}, i);
      end
      e_max = max([e_max; e]);
    end
  end
  if e_max > 1e-10
    error('CAD parts of palh1m2YR1 (%s) differ by %1.1e', ...
      methods{i_mdl}, e_max);
  end
  fprintf(['palh1m2YR1 (%s): %d CAD parts in %d poses as for ', ...
    'palh1m1YR1 (max. deviation %1.1e)\n'], methods{i_mdl}, ...
    length(C2.link), n_poses, e_max);
end
