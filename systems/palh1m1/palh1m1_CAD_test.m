% Zeichne das CAD-Modell des Roboters Yaskawa MPL-800
%
% The STL files come from the repository robmdlbib-cad (branch
% YaskawaMPL800), which has to be on the MATLAB path. They are added to
% the robot class by CAD_palh1m1YR1/palh1m1YR1_init_CAD.m when the class
% is created. Only the animation is saved, as mp4 in a temporary folder,
% which is printed at the end.

% Moritz Schappler, moritz.schappler@imes.uni-hannover.de, 2020-05
% (C) Institut für Mechatronische Systeme, Leibniz Universität Hannover

clear
clc
figinvisible = true; % false: show the figures (manual use)

if isempty(which('robmdlbib_cad_path_init.m'))
  error('Repo mit CAD-Modellen liegt nicht im Matlab-Pfad. Abbruch');
end

%% Initialisierung
RS_TE = hybroblib_create_robot_class('palh1m1', 'TE', 'palh1m1YR1');
if isempty(RS_TE.CADstruct)
  error('CAD model of palh1m1YR1 not loaded');
end
resdir = tmpDirFcn();
% Pose away from the home pose (in which the CAD model was exported)
q = pi/180*[30; -20; 10; 45];
%% Strichmodell und CAD-Modell zeichnen
% The joints of the stick model have to lie on the pivots of the CAD parts
for i_view = 1:2
  fhdl = change_current_figure(i_view, figinvisible); clf(fhdl);
  set(fhdl, 'Color', 'w', 'Position', [1 1 1000 800]);
  hold on; grid on; axis equal;
  xlabel('x in m'); ylabel('y in m'); zlabel('z in m');
  s_plot = struct('ks', [1:RS_TE.NJ, RS_TE.NJ+2], 'mode', [1 2]);
  RS_TE.plot(q, s_plot);
  if i_view == 1
    view(3);
  else
    view(q(1)*180/pi, 0); % view on the arm plane
  end
  title(sprintf('CAD- und Strich-Modell (%s)', RS_TE.descr));
end

%% Animation des CAD-Modells
% Palletizing cycle within the joint limits. The absolute angle of the
% forearm qJ2+qJ3 has to stay within the range of the U axis of the
% data sheet (-120 ... 15.5 deg); the box limits of qJ2 and qJ3 alone
% allow poses with flipped four-bar loops.
QL = pi/180*[  0,   0,   0,   0;   % home pose
             -45, -40, -20, -45;   % pick: forward and low
               0, -10,  20,   0;   % lift
              45,  20, -60,  90;   % place: rotated, arm back
               0,   0,   0,   0];
U = sum(QL(:,2:3),2)*180/pi;
assert(all(U >= -120 & U <= 15.5), 'forearm angle out of range');
[Q,~,~,t] = traj_trapez2_multipoint(QL, RS_TE.qDlim(:,2)', 0.3, 0.05, ...
  1e-3, 0.2);
fps = 15; % frames per second of the video (real time)
I = interp1(t(:), (1:length(t))', (t(1):1/fps:t(end))', 'nearest');
fhdl = change_current_figure(3, figinvisible); clf(fhdl);
set(fhdl, 'Color', 'w', 'Position', [1 1 1280 960]);
hold on; grid on; axis equal;
xlabel('x in m'); ylabel('y in m'); zlabel('z in m');
view(0, 20); % from the side: pick and place poses both at 45 deg
xlim([-0.8, 2.6]); ylim([-1.8, 1.8]); zlim([0, 2.6]); % enlarged by anim
title(sprintf('MPL800 II Animation (%s)', RS_TE.descr));
s_plot = struct('ks', [], 'mode', 2);
s_anim = struct('FrameRate', fps, ...
  'mp4_name', fullfile(resdir, 'palh1m1YR1_CAD_anim.mp4'));
t1 = tic();
RS_TE.anim(Q(I,:), [], s_anim, s_plot);
fprintf('Animation with %d frames in %1.0f s. Results in %s\n', ...
  length(I), toc(t1), resdir);
