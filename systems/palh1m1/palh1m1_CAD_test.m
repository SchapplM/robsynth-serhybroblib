% Zeichne das CAD-Modell des Roboters Yaskawa MPL-800

% Moritz Schappler, moritz.schappler@imes.uni-hannover.de, 2020-05
% (C) Institut für Mechatronische Systeme, Leibniz Universität Hannover

clear
clc

if isempty(which('robmdlbib_cad_path_init.m'))
  warning('Repo mit CAD-Modellen liegt nicht im Matlab-Pfad. Abbruch');
end

%% Initialisierung
RS_TE = hybroblib_create_robot_class('palh1m1', 'TE', 'palh1m1Bsp1');
addpath(fullfile(fileparts(which('robmdlbib_cad_path_init.m')), 'Yaskawa', 'MPL800'));
% CAD-Modell laden
RS_TE = palh1m1YR1_init_CAD(RS_TE, 'Yaskawa', 'MPL800');
% Gelenkwinkel: Neutrale Grundstellung
q = pi/180*[0; -15; 30; 0];
%% Strichmodell zeichnen
s_plot = struct( 'ks', [1:RS_TE.NJ, RS_TE.NJ+2], 'mode', 1);
figure(1);clf;
hold on;grid on;
xlabel('x in m');ylabel('y in m'); zlabel('z in m');view(3);
RS_TE.plot( q, s_plot );
title(sprintf('Strich-Modell (%s)', RS_TE.descr));

%% CAD-Modell zeichnen
s_plot = struct( 'ks', [1:RS_TE.NJ, RS_TE.NJ+2], 'mode', 2);
figure(2);clf;
hold on;grid on;
xlabel('x in m');ylabel('y in m'); zlabel('z in m');view(3);
RS_TE.plot( q, s_plot );
title(sprintf('CAD-Modell (%s)', RS_TE.descr));

%% Animation des CAD-Modells
q1 = q;
q2 = q + [-pi/6; -pi/9; -pi/9; pi/6];
[Q,QD,QDD,t] = traj_trapez2_multipoint([q1';q2'], 1, 1e-1, 1e-2, 1e-3, 0.25);
s_plot = struct( 'ks', [1:RS_TE.NJ, RS_TE.NJ+2], 'mode', 2);
s_anim = struct( 'gif_name', '');
figure(3);clf;
hold on; grid on;
xlabel('x in m');ylabel('y in m'); zlabel('z in m');view(3);
title('MPL 800 Animation');
xlim([-1.5, 1.5]);
ylim([-1.5, 1.5]);
RS_TE.anim( Q(1:50:end,:), [], s_anim, s_plot);