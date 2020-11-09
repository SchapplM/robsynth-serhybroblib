% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% fourbar1DE2 (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [1x1]
%   Generalized joint coordinates (joint angles)
% link_index [1x1 uint8]
%   index of the body frame to be returned (0=base).
% pkin [4x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[l1,l2,l3,l4]';
% 
% Output:
% Tc_mdh [4x4]
%   homogenous transformation matrices for the body frame of "link_index"

% Quelle: HybrDyn-Toolbox
% Datum: 2020-11-06 18:46
% Revision: 185df2487f6f464608cf95cf4d8edf6fc91a13d8 (2020-11-05)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = fourbar1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(1,1),uint8(0),zeros(4,1)}
assert(isreal(qJ) && all(size(qJ) == [1 1]), ...
  'fourbar1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [1x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'fourbar1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [4 1]), ...
  'fourbar1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [4x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 18:46:35
	% EndTime: 2020-11-06 18:46:36
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 18:46:36
	% EndTime: 2020-11-06 18:46:36
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (1->1), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t94 = cos(qJ(1));
	t93 = sin(qJ(1));
	t1 = [t94, -t93, 0, 0; t93, t94, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 18:46:36
	% EndTime: 2020-11-06 18:46:36
	% DurationCPUTime: 0.04s
	% Computational Cost: add. (86->18), mult. (118->19), div. (8->2), fcn. (34->4), ass. (0->14)
	t111 = pkin(2) * cos(qJ(1));
	t109 = (-0.2e1 * t111 + pkin(1)) * pkin(1);
	t107 = pkin(2) ^ 2 + t109;
	t114 = 0.1e1 / pkin(3) / t107;
	t113 = -pkin(3) - pkin(4);
	t112 = -pkin(3) + pkin(4);
	t110 = sin(qJ(1)) * pkin(2);
	t108 = t114 / 0.2e1;
	t96 = sqrt(-((pkin(2) - t113) * (pkin(2) + t113) + t109) * ((pkin(2) - t112) * (pkin(2) + t112) + t109));
	t97 = pkin(3) ^ 2 - pkin(4) ^ 2 + t107;
	t99 = -pkin(1) + t111;
	t106 = t97 * t110 + t99 * t96;
	t95 = (t96 * t110 - t99 * t97) * t108;
	t1 = [t95, t106 * t108, 0, 0 + t111; -t106 * t114 / 0.2e1, t95, 0, 0 + t110; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 18:46:36
	% EndTime: 2020-11-06 18:46:36
	% DurationCPUTime: 0.04s
	% Computational Cost: add. (85->17), mult. (116->19), div. (8->2), fcn. (32->4), ass. (0->14)
	t130 = pkin(2) * cos(qJ(1));
	t129 = (-0.2e1 * t130 + pkin(1)) * pkin(1);
	t128 = pkin(2) ^ 2 + t129;
	t134 = 0.1e1 / t128 / pkin(4);
	t133 = -pkin(3) - pkin(4);
	t132 = -pkin(3) + pkin(4);
	t131 = sin(qJ(1)) * pkin(2);
	t127 = t134 / 0.2e1;
	t116 = sqrt(-((pkin(2) - t133) * (pkin(2) + t133) + t129) * ((pkin(2) - t132) * (pkin(2) + t132) + t129));
	t117 = -pkin(3) ^ 2 + pkin(4) ^ 2 + t128;
	t119 = -pkin(1) + t130;
	t126 = -t119 * t116 + t117 * t131;
	t115 = (t116 * t131 + t119 * t117) * t127;
	t1 = [t115, -t126 * t134 / 0.2e1, 0, pkin(1) + 0; t126 * t127, t115, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end