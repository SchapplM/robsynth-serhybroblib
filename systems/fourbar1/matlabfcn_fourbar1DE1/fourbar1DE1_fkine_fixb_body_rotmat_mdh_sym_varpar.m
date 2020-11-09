% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% fourbar1DE1 (for one body)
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
% Datum: 2020-11-06 18:45
% Revision: 185df2487f6f464608cf95cf4d8edf6fc91a13d8 (2020-11-05)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = fourbar1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(1,1),uint8(0),zeros(4,1)}
assert(isreal(qJ) && all(size(qJ) == [1 1]), ...
  'fourbar1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [1x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'fourbar1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [4 1]), ...
  'fourbar1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [4x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 18:44:57
	% EndTime: 2020-11-06 18:44:57
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 18:44:57
	% EndTime: 2020-11-06 18:44:57
	% DurationCPUTime: 0.07s
	% Computational Cost: add. (1->1), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t85 = cos(qJ(1));
	t84 = sin(qJ(1));
	t1 = [t85, -t84, 0, 0; t84, t85, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 18:44:57
	% EndTime: 2020-11-06 18:44:57
	% DurationCPUTime: 0.04s
	% Computational Cost: add. (86->18), mult. (118->19), div. (8->2), fcn. (34->4), ass. (0->14)
	t102 = pkin(2) * cos(qJ(1));
	t100 = (-0.2e1 * t102 + pkin(1)) * pkin(1);
	t99 = pkin(2) ^ 2 + t100;
	t105 = 0.1e1 / t99 / pkin(3);
	t104 = -pkin(3) - pkin(4);
	t103 = -pkin(3) + pkin(4);
	t101 = sin(qJ(1)) * pkin(2);
	t98 = t105 / 0.2e1;
	t87 = sqrt(-((pkin(2) - t104) * (pkin(2) + t104) + t100) * ((pkin(2) - t103) * (pkin(2) + t103) + t100));
	t88 = pkin(3) ^ 2 - pkin(4) ^ 2 + t99;
	t90 = -pkin(1) + t102;
	t97 = t88 * t101 + t90 * t87;
	t86 = (t87 * t101 - t90 * t88) * t98;
	t1 = [t86, t97 * t98, 0, 0 + t102; -t97 * t105 / 0.2e1, t86, 0, 0 + t101; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 18:44:57
	% EndTime: 2020-11-06 18:44:57
	% DurationCPUTime: 0.04s
	% Computational Cost: add. (85->17), mult. (116->19), div. (8->2), fcn. (32->4), ass. (0->14)
	t121 = pkin(2) * cos(qJ(1));
	t120 = (-0.2e1 * t121 + pkin(1)) * pkin(1);
	t119 = pkin(2) ^ 2 + t120;
	t125 = 0.1e1 / t119 / pkin(4);
	t124 = -pkin(3) - pkin(4);
	t123 = -pkin(3) + pkin(4);
	t122 = sin(qJ(1)) * pkin(2);
	t118 = t125 / 0.2e1;
	t107 = sqrt(-((pkin(2) - t124) * (pkin(2) + t124) + t120) * ((pkin(2) - t123) * (pkin(2) + t123) + t120));
	t108 = -pkin(3) ^ 2 + pkin(4) ^ 2 + t119;
	t110 = -pkin(1) + t121;
	t117 = -t110 * t107 + t108 * t122;
	t106 = (t107 * t122 + t110 * t108) * t118;
	t1 = [t106, -t117 * t125 / 0.2e1, 0, pkin(1) + 0; t117 * t118, t106, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end