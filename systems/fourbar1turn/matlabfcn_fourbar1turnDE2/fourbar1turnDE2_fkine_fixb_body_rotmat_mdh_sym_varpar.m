% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% fourbar1turnDE2 (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [2x1]
%   Generalized joint coordinates (joint angles)
% link_index [1x1 uint8]
%   index of the body frame to be returned (0=base).
% pkin [5x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[l1,l2,l3,l4,l5]';
% 
% Output:
% Tc_mdh [4x4]
%   homogenous transformation matrices for the body frame of "link_index"

% Quelle: HybrDyn-Toolbox
% Datum: 2020-11-07 12:27
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = fourbar1turnDE2_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(2,1),uint8(0),zeros(5,1)}
assert(isreal(qJ) && all(size(qJ) == [2 1]), ...
  'fourbar1turnDE2_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [2x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'fourbar1turnDE2_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [5 1]), ...
  'fourbar1turnDE2_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [5x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:26:54
	% EndTime: 2020-11-07 12:26:54
	% DurationCPUTime: 0.08s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:26:54
	% EndTime: 2020-11-07 12:26:54
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t90 = cos(qJ(1));
	t89 = sin(qJ(1));
	t1 = [t90, -t89, 0, 0; t89, t90, 0, 0; 0, 0, 1, pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:26:54
	% EndTime: 2020-11-07 12:26:54
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (4->4), mult. (4->4), div. (0->0), fcn. (12->4), ass. (0->5)
	t94 = cos(qJ(1));
	t93 = cos(qJ(2));
	t92 = sin(qJ(1));
	t91 = sin(qJ(2));
	t1 = [t94 * t93, -t94 * t91, t92, 0; t92 * t93, -t92 * t91, -t94, 0; t91, t93, 0, pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:26:54
	% EndTime: 2020-11-07 12:26:54
	% DurationCPUTime: 0.06s
	% Computational Cost: add. (267->26), mult. (345->24), div. (24->2), fcn. (119->9), ass. (0->18)
	t116 = -pkin(3) - pkin(4);
	t115 = -pkin(3) + pkin(4);
	t103 = sin(qJ(2));
	t114 = pkin(1) * t103;
	t105 = cos(qJ(2));
	t113 = pkin(2) * t105;
	t111 = (-0.2e1 * t113 + pkin(1)) * pkin(1);
	t110 = pkin(2) ^ 2 + t111;
	t112 = 0.1e1 / t110 / pkin(3);
	t106 = cos(qJ(1));
	t104 = sin(qJ(1));
	t101 = pkin(1) * t105 - pkin(2);
	t99 = pkin(3) ^ 2 - pkin(4) ^ 2 + t110;
	t98 = sqrt(-((pkin(2) - t116) * (pkin(2) + t116) + t111) * ((pkin(2) - t115) * (pkin(2) + t115) + t111));
	t97 = qJ(2) + atan2((-t101 * t98 + t99 * t114) * t112, (-t101 * t99 - t98 * t114) * t112);
	t96 = cos(t97);
	t95 = sin(t97);
	t1 = [-t106 * t96, t106 * t95, t104, t106 * t113 + 0; -t104 * t96, t104 * t95, -t106, t104 * t113 + 0; -t95, -t96, 0, t103 * pkin(2) + pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:26:54
	% EndTime: 2020-11-07 12:26:54
	% DurationCPUTime: 0.06s
	% Computational Cost: add. (258->22), mult. (354->24), div. (24->2), fcn. (116->9), ass. (0->16)
	t138 = -pkin(3) - pkin(4);
	t137 = -pkin(3) + pkin(4);
	t136 = sin(qJ(2)) * pkin(2);
	t135 = pkin(2) * cos(qJ(2));
	t133 = (-0.2e1 * t135 + pkin(1)) * pkin(1);
	t132 = pkin(2) ^ 2 + t133;
	t134 = 0.1e1 / t132 / pkin(4);
	t128 = cos(qJ(1));
	t126 = sin(qJ(1));
	t123 = pkin(1) - t135;
	t121 = -pkin(3) ^ 2 + pkin(4) ^ 2 + t132;
	t120 = sqrt(-((pkin(2) - t138) * (pkin(2) + t138) + t133) * ((pkin(2) - t137) * (pkin(2) + t137) + t133));
	t119 = atan2((t123 * t120 + t121 * t136) * t134 / 0.2e1, -(-t120 * t136 + t123 * t121) * t134 / 0.2e1);
	t118 = cos(t119);
	t117 = sin(t119);
	t1 = [t128 * t118, -t128 * t117, t126, t128 * pkin(1) + 0; t126 * t118, -t126 * t117, -t128, t126 * pkin(1) + 0; t117, t118, 0, pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end