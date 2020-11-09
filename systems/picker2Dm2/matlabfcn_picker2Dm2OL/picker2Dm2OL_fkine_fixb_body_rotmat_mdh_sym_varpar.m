% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% picker2Dm2OL (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [12x1]
%   Generalized joint coordinates (joint angles)
% link_index [1x1 uint8]
%   index of the body frame to be returned (0=base).
% pkin [8x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[L1,L2,L3,L4,L5,L6,e,phi05]';
% 
% Output:
% Tc_mdh [4x4]
%   homogenous transformation matrices for the body frame of "link_index"

% Quelle: HybrDyn-Toolbox
% Datum: 2020-11-07 20:27
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = picker2Dm2OL_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(12,1),uint8(0),zeros(8,1)}
assert(isreal(qJ) && all(size(qJ) == [12 1]), ...
  'picker2Dm2OL_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [12x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'picker2Dm2OL_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [8 1]), ...
  'picker2Dm2OL_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [8x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:27:29
	% EndTime: 2020-11-07 20:27:29
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:27:29
	% EndTime: 2020-11-07 20:27:29
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (3->3), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t77 = cos(qJ(1));
	t76 = sin(qJ(1));
	t1 = [-t77, t76, 0, 0; -t76, -t77, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:27:29
	% EndTime: 2020-11-07 20:27:29
	% DurationCPUTime: 0.05s
	% Computational Cost: add. (9->6), mult. (2->2), div. (0->0), fcn. (6->4), ass. (0->4)
	t80 = qJ(1) + qJ(2);
	t79 = cos(t80);
	t78 = sin(t80);
	t1 = [-t79, t78, 0, -cos(qJ(1)) * pkin(1) + 0; -t78, -t79, 0, -sin(qJ(1)) * pkin(1) + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:27:29
	% EndTime: 2020-11-07 20:27:29
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (15->7), mult. (4->4), div. (0->0), fcn. (8->6), ass. (0->5)
	t84 = qJ(1) + qJ(2);
	t83 = qJ(3) + t84;
	t82 = cos(t83);
	t81 = sin(t83);
	t1 = [t82, -t81, 0, -pkin(2) * cos(t84) - cos(qJ(1)) * pkin(1) + 0; t81, t82, 0, -pkin(2) * sin(t84) - sin(qJ(1)) * pkin(1) + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:27:29
	% EndTime: 2020-11-07 20:27:29
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (17->9), mult. (4->4), div. (0->0), fcn. (8->6), ass. (0->5)
	t88 = qJ(1) + qJ(2);
	t87 = qJ(4) + t88;
	t86 = cos(t87);
	t85 = sin(t87);
	t1 = [-t86, t85, 0, -pkin(3) * cos(t88) - cos(qJ(1)) * pkin(1) + 0; -t85, -t86, 0, -pkin(3) * sin(t88) - sin(qJ(1)) * pkin(1) + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:27:29
	% EndTime: 2020-11-07 20:27:29
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (7->4), mult. (2->2), div. (0->0), fcn. (6->4), ass. (0->4)
	t91 = pkin(8) + qJ(5);
	t90 = cos(t91);
	t89 = sin(t91);
	t1 = [t90, -t89, 0, cos(pkin(8)) * pkin(5) + 0; t89, t90, 0, sin(pkin(8)) * pkin(5) + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:27:29
	% EndTime: 2020-11-07 20:27:29
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (11->4), mult. (2->2), div. (0->0), fcn. (6->4), ass. (0->4)
	t94 = qJ(1) + qJ(2) + qJ(6);
	t93 = cos(t94);
	t92 = sin(t94);
	t1 = [t93, -t92, 0, -cos(qJ(1)) * pkin(1) + 0; t92, t93, 0, -sin(qJ(1)) * pkin(1) + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 7
	% From fkine_7_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:27:29
	% EndTime: 2020-11-07 20:27:29
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t96 = cos(qJ(7));
	t95 = sin(qJ(7));
	t1 = [t95, t96, 0, pkin(7) + 0; -t96, t95, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 8
	% From fkine_8_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:27:29
	% EndTime: 2020-11-07 20:27:29
	% DurationCPUTime: 0.05s
	% Computational Cost: add. (7->4), mult. (2->2), div. (0->0), fcn. (6->4), ass. (0->4)
	t99 = qJ(1) + qJ(8);
	t98 = cos(t99);
	t97 = sin(t99);
	t1 = [t98, -t97, 0, -cos(qJ(1)) * pkin(1) + 0; t97, t98, 0, -sin(qJ(1)) * pkin(1) + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 9
	% From fkine_9_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:27:29
	% EndTime: 2020-11-07 20:27:29
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (27->12), mult. (6->6), div. (0->0), fcn. (10->8), ass. (0->6)
	t104 = qJ(1) + qJ(2);
	t103 = qJ(3) + t104;
	t102 = qJ(9) + t103;
	t101 = cos(t102);
	t100 = sin(t102);
	t1 = [-t101, t100, 0, -pkin(2) * cos(t104) + pkin(6) * cos(t103) - cos(qJ(1)) * pkin(1) + 0; -t100, -t101, 0, -pkin(2) * sin(t104) + pkin(6) * sin(t103) - sin(qJ(1)) * pkin(1) + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 10
	% From fkine_10_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:27:29
	% EndTime: 2020-11-07 20:27:29
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (25->10), mult. (6->6), div. (0->0), fcn. (10->8), ass. (0->6)
	t109 = qJ(1) + qJ(2);
	t108 = qJ(4) + t109;
	t107 = qJ(10) + t108;
	t106 = cos(t107);
	t105 = sin(t107);
	t1 = [t106, -t105, 0, -pkin(3) * cos(t109) - pkin(4) * cos(t108) - cos(qJ(1)) * pkin(1) + 0; t105, t106, 0, -pkin(3) * sin(t109) - pkin(4) * sin(t108) - sin(qJ(1)) * pkin(1) + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end