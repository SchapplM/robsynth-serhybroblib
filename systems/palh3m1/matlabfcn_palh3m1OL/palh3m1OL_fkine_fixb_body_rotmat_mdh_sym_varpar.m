% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh3m1OL (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [10x1]
%   Generalized joint coordinates (joint angles)
% link_index [1x1 uint8]
%   index of the body frame to be returned (0=base).
% pkin [16x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[AB,BC,BE,BG,DC,DT2,EP,GH,GP,HW,OT1,T1A,T1T2,phi410,phi78,phi79]';
% 
% Output:
% Tc_mdh [4x4]
%   homogenous transformation matrices for the body frame of "link_index"

% Quelle: HybrDyn-Toolbox
% Datum: 2020-11-07 16:27
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh3m1OL_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(10,1),uint8(0),zeros(16,1)}
assert(isreal(qJ) && all(size(qJ) == [10 1]), ...
  'palh3m1OL_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [10x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh3m1OL_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [16 1]), ...
  'palh3m1OL_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [16x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:27:51
	% EndTime: 2020-11-07 16:27:51
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:27:51
	% EndTime: 2020-11-07 16:27:51
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t100 = cos(qJ(1));
	t99 = sin(qJ(1));
	t1 = [t100, -t99, 0, 0; t99, t100, 0, 0; 0, 0, 1, pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:27:51
	% EndTime: 2020-11-07 16:27:51
	% DurationCPUTime: 0.05s
	% Computational Cost: add. (6->6), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t104 = cos(qJ(1));
	t103 = cos(qJ(2));
	t102 = sin(qJ(1));
	t101 = sin(qJ(2));
	t1 = [t104 * t103, -t104 * t101, t102, t104 * pkin(12) + 0; t102 * t103, -t102 * t101, -t104, t102 * pkin(12) + 0; t101, t103, 0, pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:27:51
	% EndTime: 2020-11-07 16:27:51
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (17->11), mult. (9->8), div. (0->0), fcn. (17->6), ass. (0->7)
	t110 = cos(qJ(1));
	t109 = sin(qJ(1));
	t108 = qJ(2) + qJ(3);
	t107 = cos(t108);
	t106 = sin(t108);
	t105 = cos(qJ(2)) * pkin(1) + pkin(12);
	t1 = [-t110 * t107, t110 * t106, t109, t110 * t105 + 0; -t109 * t107, t109 * t106, -t110, t109 * t105 + 0; -t106, -t107, 0, sin(qJ(2)) * pkin(1) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:27:51
	% EndTime: 2020-11-07 16:27:51
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (29->14), mult. (12->10), div. (0->0), fcn. (20->8), ass. (0->8)
	t115 = qJ(2) + qJ(3);
	t117 = cos(qJ(1));
	t116 = sin(qJ(1));
	t114 = qJ(4) + t115;
	t113 = cos(t114);
	t112 = sin(t114);
	t111 = -pkin(4) * cos(t115) + cos(qJ(2)) * pkin(1) + pkin(12);
	t1 = [-t117 * t113, t117 * t112, t116, t117 * t111 + 0; -t116 * t113, t116 * t112, -t117, t116 * t111 + 0; -t112, -t113, 0, -pkin(4) * sin(t115) + sin(qJ(2)) * pkin(1) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:27:51
	% EndTime: 2020-11-07 16:27:51
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (55->20), mult. (34->22), div. (0->0), fcn. (47->10), ass. (0->14)
	t123 = sin(qJ(5));
	t124 = sin(qJ(1));
	t131 = t124 * t123;
	t125 = cos(qJ(5));
	t130 = t124 * t125;
	t126 = cos(qJ(1));
	t129 = t126 * t123;
	t128 = t126 * t125;
	t122 = qJ(2) + qJ(3);
	t121 = qJ(4) + t122;
	t119 = sin(t121);
	t120 = cos(t121);
	t127 = -pkin(8) * t120 - pkin(10) * t119 - pkin(4) * cos(t122) + cos(qJ(2)) * pkin(1) + pkin(12);
	t1 = [-t120 * t128 + t131, t120 * t129 + t130, -t126 * t119, t127 * t126 + 0; -t120 * t130 - t129, t120 * t131 - t128, -t124 * t119, t127 * t124 + 0; -t119 * t125, t119 * t123, t120, -t119 * pkin(8) + t120 * pkin(10) - pkin(4) * sin(t122) + sin(qJ(2)) * pkin(1) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:27:51
	% EndTime: 2020-11-07 16:27:51
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (7->7), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t135 = cos(qJ(1));
	t134 = cos(qJ(6));
	t133 = sin(qJ(1));
	t132 = sin(qJ(6));
	t1 = [t135 * t134, -t135 * t132, t133, -t135 * pkin(6) + 0; t133 * t134, -t133 * t132, -t135, -t133 * pkin(6) + 0; t132, t134, 0, pkin(13) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 7
	% From fkine_7_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:27:51
	% EndTime: 2020-11-07 16:27:51
	% DurationCPUTime: 0.06s
	% Computational Cost: add. (15->9), mult. (9->8), div. (0->0), fcn. (17->6), ass. (0->7)
	t141 = cos(qJ(1));
	t140 = sin(qJ(1));
	t139 = qJ(2) + qJ(7);
	t138 = cos(t139);
	t137 = sin(t139);
	t136 = cos(qJ(2)) * pkin(1) + pkin(12);
	t1 = [t141 * t138, -t141 * t137, t140, t141 * t136 + 0; t140 * t138, -t140 * t137, -t141, t140 * t136 + 0; t137, t138, 0, sin(qJ(2)) * pkin(1) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 8
	% From fkine_8_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:27:51
	% EndTime: 2020-11-07 16:27:51
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (39->15), mult. (12->10), div. (0->0), fcn. (20->8), ass. (0->8)
	t146 = pkin(15) - qJ(7) - qJ(2);
	t148 = cos(qJ(1));
	t147 = sin(qJ(1));
	t145 = -qJ(8) + t146;
	t144 = cos(t145);
	t143 = sin(t145);
	t142 = pkin(3) * cos(t146) + cos(qJ(2)) * pkin(1) + pkin(12);
	t1 = [-t148 * t144, -t148 * t143, t147, t148 * t142 + 0; -t147 * t144, -t147 * t143, -t148, t147 * t142 + 0; t143, -t144, 0, -pkin(3) * sin(t146) + sin(qJ(2)) * pkin(1) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end