% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% fourbar1turnDE1 (for one body)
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
% Datum: 2020-11-07 12:25
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = fourbar1turnDE1_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(2,1),uint8(0),zeros(5,1)}
assert(isreal(qJ) && all(size(qJ) == [2 1]), ...
  'fourbar1turnDE1_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [2x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'fourbar1turnDE1_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [5 1]), ...
  'fourbar1turnDE1_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [5x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:25:03
	% EndTime: 2020-11-07 12:25:03
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:25:03
	% EndTime: 2020-11-07 12:25:03
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t102 = cos(qJ(1));
	t101 = sin(qJ(1));
	t1 = [t102, -t101, 0, 0; t101, t102, 0, 0; 0, 0, 1, pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:25:03
	% EndTime: 2020-11-07 12:25:04
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (4->4), mult. (4->4), div. (0->0), fcn. (12->4), ass. (0->5)
	t106 = cos(qJ(1));
	t105 = cos(qJ(2));
	t104 = sin(qJ(1));
	t103 = sin(qJ(2));
	t1 = [t106 * t105, -t106 * t103, t104, 0; t104 * t105, -t104 * t103, -t106, 0; t103, t105, 0, pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:25:04
	% EndTime: 2020-11-07 12:25:04
	% DurationCPUTime: 0.07s
	% Computational Cost: add. (515->24), mult. (697->28), div. (48->2), fcn. (243->9), ass. (0->20)
	t130 = -pkin(3) - pkin(4);
	t129 = -pkin(3) + pkin(4);
	t115 = sin(qJ(2));
	t128 = pkin(1) * t115;
	t117 = cos(qJ(2));
	t127 = pkin(2) * t117;
	t125 = (-0.2e1 * t127 + pkin(1)) * pkin(1);
	t124 = pkin(2) ^ 2 + t125;
	t126 = 0.1e1 / t124 / pkin(3);
	t110 = sqrt(-((pkin(2) - t130) * (pkin(2) + t130) + t125) * ((pkin(2) - t129) * (pkin(2) + t129) + t125));
	t111 = pkin(3) ^ 2 - pkin(4) ^ 2 + t124;
	t113 = pkin(1) * t117 - pkin(2);
	t109 = atan2((-t113 * t110 + t111 * t128) * t126, (-t110 * t128 - t113 * t111) * t126);
	t107 = sin(t109);
	t108 = cos(t109);
	t123 = t117 * t107 + t115 * t108;
	t122 = t115 * t107 - t117 * t108;
	t118 = cos(qJ(1));
	t116 = sin(qJ(1));
	t1 = [t122 * t118, t123 * t118, t116, t118 * t127 + 0; t122 * t116, t123 * t116, -t118, t116 * t127 + 0; -t123, t122, 0, t115 * pkin(2) + pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:25:04
	% EndTime: 2020-11-07 12:25:04
	% DurationCPUTime: 0.06s
	% Computational Cost: add. (258->22), mult. (354->24), div. (24->2), fcn. (116->9), ass. (0->16)
	t152 = -pkin(3) - pkin(4);
	t151 = -pkin(3) + pkin(4);
	t150 = sin(qJ(2)) * pkin(2);
	t149 = pkin(2) * cos(qJ(2));
	t147 = (-0.2e1 * t149 + pkin(1)) * pkin(1);
	t146 = pkin(2) ^ 2 + t147;
	t148 = 0.1e1 / t146 / pkin(4);
	t142 = cos(qJ(1));
	t140 = sin(qJ(1));
	t137 = pkin(1) - t149;
	t135 = -pkin(3) ^ 2 + pkin(4) ^ 2 + t146;
	t134 = sqrt(-((pkin(2) - t152) * (pkin(2) + t152) + t147) * ((pkin(2) - t151) * (pkin(2) + t151) + t147));
	t133 = atan2((t137 * t134 + t135 * t150) * t148 / 0.2e1, -(-t134 * t150 + t137 * t135) * t148 / 0.2e1);
	t132 = cos(t133);
	t131 = sin(t133);
	t1 = [t142 * t132, -t142 * t131, t140, t142 * pkin(1) + 0; t140 * t132, -t140 * t131, -t142, t140 * pkin(1) + 0; t131, t132, 0, pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end