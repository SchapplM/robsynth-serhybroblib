% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh2m2OL (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [6x1]
%   Generalized joint coordinates (joint angles)
% link_index [1x1 uint8]
%   index of the body frame to be returned (0=base).
% pkin [5x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[A2Off,A3Off,A4Off,L1,L2]';
% 
% Output:
% Tc_mdh [4x4]
%   homogenous transformation matrices for the body frame of "link_index"

% Quelle: HybrDyn-Toolbox
% Datum: 2020-11-07 14:43
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh2m2OL_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(6,1),uint8(0),zeros(5,1)}
assert(isreal(qJ) && all(size(qJ) == [6 1]), ...
  'palh2m2OL_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [6x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh2m2OL_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [5 1]), ...
  'palh2m2OL_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [5x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:42:56
	% EndTime: 2020-11-07 14:42:56
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:42:56
	% EndTime: 2020-11-07 14:42:56
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (1->1), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t51 = cos(qJ(1));
	t50 = sin(qJ(1));
	t1 = [t51, -t50, 0, 0; t50, t51, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:42:56
	% EndTime: 2020-11-07 14:42:56
	% DurationCPUTime: 0.06s
	% Computational Cost: add. (5->5), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t55 = cos(qJ(1));
	t54 = cos(qJ(2));
	t53 = sin(qJ(1));
	t52 = sin(qJ(2));
	t1 = [t55 * t54, -t55 * t52, t53, pkin(1) * t55 + 0; t53 * t54, -t53 * t52, -t55, pkin(1) * t53 + 0; t52, t54, 0, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:42:56
	% EndTime: 2020-11-07 14:42:56
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (14->8), mult. (9->8), div. (0->0), fcn. (17->6), ass. (0->7)
	t61 = cos(qJ(1));
	t60 = sin(qJ(1));
	t59 = qJ(2) + qJ(3);
	t58 = cos(t59);
	t57 = sin(t59);
	t56 = cos(qJ(2)) * pkin(4) + pkin(1);
	t1 = [t61 * t58, -t61 * t57, t60, t61 * t56 + 0; t60 * t58, -t60 * t57, -t61, t60 * t56 + 0; t57, t58, 0, sin(qJ(2)) * pkin(4) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:42:56
	% EndTime: 2020-11-07 14:42:56
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (26->11), mult. (12->10), div. (0->0), fcn. (20->8), ass. (0->8)
	t66 = qJ(2) + qJ(3);
	t68 = cos(qJ(1));
	t67 = sin(qJ(1));
	t65 = qJ(4) + t66;
	t64 = cos(t65);
	t63 = sin(t65);
	t62 = pkin(2) * cos(t66) + cos(qJ(2)) * pkin(4) + pkin(1);
	t1 = [t68 * t64, -t68 * t63, t67, t68 * t62 + 0; t67 * t64, -t67 * t63, -t68, t67 * t62 + 0; t63, t64, 0, pkin(2) * sin(t66) + sin(qJ(2)) * pkin(4) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:42:56
	% EndTime: 2020-11-07 14:42:56
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (41->14), mult. (15->12), div. (0->0), fcn. (23->10), ass. (0->9)
	t74 = qJ(2) + qJ(3);
	t73 = qJ(4) + t74;
	t76 = cos(qJ(1));
	t75 = sin(qJ(1));
	t72 = qJ(5) + t73;
	t71 = cos(t72);
	t70 = sin(t72);
	t69 = pkin(2) * cos(t74) + pkin(5) * cos(t73) + cos(qJ(2)) * pkin(4) + pkin(1);
	t1 = [t76 * t71, -t76 * t70, t75, t76 * t69 + 0; t75 * t71, -t75 * t70, -t76, t75 * t69 + 0; t70, t71, 0, pkin(2) * sin(t74) + pkin(5) * sin(t73) + sin(qJ(2)) * pkin(4) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:42:56
	% EndTime: 2020-11-07 14:42:56
	% DurationCPUTime: 0.04s
	% Computational Cost: add. (66->20), mult. (32->22), div. (0->0), fcn. (45->12), ass. (0->15)
	t83 = sin(qJ(6));
	t84 = sin(qJ(1));
	t91 = t84 * t83;
	t85 = cos(qJ(6));
	t90 = t84 * t85;
	t86 = cos(qJ(1));
	t89 = t86 * t83;
	t88 = t86 * t85;
	t82 = qJ(2) + qJ(3);
	t81 = qJ(4) + t82;
	t80 = qJ(5) + t81;
	t79 = cos(t80);
	t87 = pkin(3) * t79 + pkin(2) * cos(t82) + pkin(5) * cos(t81) + cos(qJ(2)) * pkin(4) + pkin(1);
	t78 = sin(t80);
	t1 = [t79 * t88 - t91, -t79 * t89 - t90, -t86 * t78, t87 * t86 + 0; t79 * t90 + t89, -t79 * t91 + t88, -t84 * t78, t87 * t84 + 0; t78 * t85, -t78 * t83, t79, t78 * pkin(3) + pkin(2) * sin(t82) + pkin(5) * sin(t81) + sin(qJ(2)) * pkin(4) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end