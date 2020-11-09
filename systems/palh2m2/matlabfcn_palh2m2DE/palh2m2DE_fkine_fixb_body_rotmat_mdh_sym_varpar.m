% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh2m2DE (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [4x1]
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
% Datum: 2020-11-07 14:41
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh2m2DE_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(4,1),uint8(0),zeros(5,1)}
assert(isreal(qJ) && all(size(qJ) == [4 1]), ...
  'palh2m2DE_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [4x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh2m2DE_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [5 1]), ...
  'palh2m2DE_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [5x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:41:37
	% EndTime: 2020-11-07 14:41:37
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:41:37
	% EndTime: 2020-11-07 14:41:37
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (1->1), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t29 = cos(qJ(1));
	t28 = sin(qJ(1));
	t1 = [t29, -t28, 0, 0; t28, t29, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:41:37
	% EndTime: 2020-11-07 14:41:37
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (5->5), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t33 = cos(qJ(1));
	t32 = cos(qJ(2));
	t31 = sin(qJ(1));
	t30 = sin(qJ(2));
	t1 = [t33 * t32, -t33 * t30, t31, t33 * pkin(1) + 0; t31 * t32, -t31 * t30, -t33, t31 * pkin(1) + 0; t30, t32, 0, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:41:37
	% EndTime: 2020-11-07 14:41:37
	% DurationCPUTime: 0.05s
	% Computational Cost: add. (6->5), mult. (5->4), div. (0->0), fcn. (9->4), ass. (0->4)
	t36 = cos(qJ(1));
	t35 = sin(qJ(1));
	t34 = cos(qJ(2)) * pkin(4) + pkin(1);
	t1 = [t36, 0, t35, t34 * t36 + 0; t35, 0, -t36, t34 * t35 + 0; 0, 1, 0, sin(qJ(2)) * pkin(4) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:41:37
	% EndTime: 2020-11-07 14:41:37
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (10->8), mult. (9->8), div. (0->0), fcn. (17->6), ass. (0->6)
	t41 = cos(qJ(1));
	t40 = cos(qJ(3));
	t39 = sin(qJ(1));
	t38 = sin(qJ(3));
	t37 = pkin(2) + cos(qJ(2)) * pkin(4) + pkin(1);
	t1 = [t41 * t40, -t41 * t38, t39, t41 * t37 + 0; t39 * t40, -t39 * t38, -t41, t39 * t37 + 0; t38, t40, 0, sin(qJ(2)) * pkin(4) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:41:37
	% EndTime: 2020-11-07 14:41:37
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (11->8), mult. (8->6), div. (0->0), fcn. (12->6), ass. (0->4)
	t44 = cos(qJ(1));
	t43 = sin(qJ(1));
	t42 = pkin(2) + cos(qJ(3)) * pkin(5) + cos(qJ(2)) * pkin(4) + pkin(1);
	t1 = [t44, 0, t43, t44 * t42 + 0; t43, 0, -t44, t43 * t42 + 0; 0, 1, 0, sin(qJ(3)) * pkin(5) + sin(qJ(2)) * pkin(4) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:41:37
	% EndTime: 2020-11-07 14:41:37
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (16->11), mult. (16->10), div. (0->0), fcn. (24->8), ass. (0->8)
	t51 = cos(qJ(1));
	t50 = cos(qJ(4));
	t49 = sin(qJ(1));
	t48 = sin(qJ(4));
	t47 = -t49 * t48 + t51 * t50;
	t46 = t51 * t48 + t49 * t50;
	t45 = cos(qJ(2)) * pkin(4) + cos(qJ(3)) * pkin(5) + pkin(1) + pkin(2) + pkin(3);
	t1 = [t47, -t46, 0, t45 * t51 + 0; t46, t47, 0, t45 * t49 + 0; 0, 0, 1, sin(qJ(3)) * pkin(5) + sin(qJ(2)) * pkin(4) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end