% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% fourbar1turnTE (for one body)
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
% Datum: 2020-11-07 12:23
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = fourbar1turnTE_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(2,1),uint8(0),zeros(5,1)}
assert(isreal(qJ) && all(size(qJ) == [2 1]), ...
  'fourbar1turnTE_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [2x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'fourbar1turnTE_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [5 1]), ...
  'fourbar1turnTE_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [5x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:23:24
	% EndTime: 2020-11-07 12:23:24
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:23:24
	% EndTime: 2020-11-07 12:23:24
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t111 = cos(qJ(1));
	t110 = sin(qJ(1));
	t1 = [t111, -t110, 0, 0; t110, t111, 0, 0; 0, 0, 1, pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:23:24
	% EndTime: 2020-11-07 12:23:24
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (4->4), mult. (4->4), div. (0->0), fcn. (12->4), ass. (0->5)
	t115 = cos(qJ(1));
	t114 = cos(qJ(2));
	t113 = sin(qJ(1));
	t112 = sin(qJ(2));
	t1 = [t115 * t114, -t115 * t112, t113, 0; t113 * t114, -t113 * t112, -t115, 0; t112, t114, 0, pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:23:24
	% EndTime: 2020-11-07 12:23:24
	% DurationCPUTime: 0.11s
	% Computational Cost: add. (263->24), mult. (373->31), div. (24->2), fcn. (123->6), ass. (0->20)
	t125 = cos(qJ(2));
	t136 = pkin(2) * t125;
	t134 = (-0.2e1 * t136 + pkin(1)) * pkin(1);
	t139 = -pkin(3) + pkin(4);
	t140 = -pkin(3) - pkin(4);
	t118 = sqrt(-((pkin(2) - t140) * (pkin(2) + t140) + t134) * ((pkin(2) - t139) * (pkin(2) + t139) + t134));
	t133 = pkin(2) ^ 2 + t134;
	t119 = pkin(3) ^ 2 - pkin(4) ^ 2 + t133;
	t121 = pkin(1) * t125 - pkin(2);
	t123 = sin(qJ(2));
	t137 = pkin(1) * t123;
	t116 = -t118 * t137 - t119 * t121;
	t117 = -t118 * t121 + t119 * t137;
	t135 = 0.1e1 / t133 / pkin(3);
	t138 = t123 / 0.2e1;
	t131 = (t125 * t117 / 0.2e1 + t116 * t138) * t135;
	t130 = (t117 * t138 - t125 * t116 / 0.2e1) * t135;
	t126 = cos(qJ(1));
	t124 = sin(qJ(1));
	t1 = [t126 * t130, t126 * t131, t124, t126 * t136 + 0; t124 * t130, t124 * t131, -t126, t124 * t136 + 0; -t131, t130, 0, pkin(2) * t123 + pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:23:24
	% EndTime: 2020-11-07 12:23:24
	% DurationCPUTime: 0.04s
	% Computational Cost: add. (130->20), mult. (180->26), div. (12->2), fcn. (56->6), ass. (0->18)
	t164 = -pkin(3) - pkin(4);
	t163 = -pkin(3) + pkin(4);
	t162 = sin(qJ(2)) * pkin(2);
	t161 = pkin(2) * cos(qJ(2));
	t159 = (-0.2e1 * t161 + pkin(1)) * pkin(1);
	t158 = pkin(2) ^ 2 + t159;
	t160 = 0.1e1 / t158 / pkin(4);
	t157 = -t160 / 0.2e1;
	t149 = sin(qJ(1));
	t156 = t149 * t157;
	t151 = cos(qJ(1));
	t155 = t151 * t157;
	t146 = pkin(1) - t161;
	t144 = -pkin(3) ^ 2 + pkin(4) ^ 2 + t158;
	t143 = sqrt(-((pkin(2) - t164) * (pkin(2) + t164) + t159) * ((pkin(2) - t163) * (pkin(2) + t163) + t159));
	t142 = t146 * t143 + t144 * t162;
	t141 = -t143 * t162 + t146 * t144;
	t1 = [t141 * t155, t142 * t155, t149, t151 * pkin(1) + 0; t141 * t156, t142 * t156, -t151, t149 * pkin(1) + 0; t142 * t160 / 0.2e1, t141 * t157, 0, pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end