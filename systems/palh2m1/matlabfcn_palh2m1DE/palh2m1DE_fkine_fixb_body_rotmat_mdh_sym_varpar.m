% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh2m1DE (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [4x1]
%   Generalized joint coordinates (joint angles)
% link_index [1x1 uint8]
%   index of the body frame to be returned (0=base).
% pkin [6x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[a2,a3,a4,a5,d1,d5]';
% 
% Output:
% Tc_mdh [4x4]
%   homogenous transformation matrices for the body frame of "link_index"

% Quelle: HybrDyn-Toolbox
% Datum: 2020-11-07 14:38
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh2m1DE_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(4,1),uint8(0),zeros(6,1)}
assert(isreal(qJ) && all(size(qJ) == [4 1]), ...
  'palh2m1DE_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [4x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh2m1DE_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [6 1]), ...
  'palh2m1DE_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [6x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:38:02
	% EndTime: 2020-11-07 14:38:02
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:38:02
	% EndTime: 2020-11-07 14:38:02
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t33 = cos(qJ(1));
	t32 = sin(qJ(1));
	t1 = [t33, -t32, 0, 0; t32, t33, 0, 0; 0, 0, 1, pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:38:02
	% EndTime: 2020-11-07 14:38:02
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (8->8), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t37 = cos(qJ(1));
	t36 = cos(qJ(2));
	t35 = sin(qJ(1));
	t34 = sin(qJ(2));
	t1 = [t37 * t36, -t37 * t34, -t35, t37 * pkin(1) + 0; t35 * t36, -t35 * t34, t37, t35 * pkin(1) + 0; -t34, -t36, 0, pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:38:02
	% EndTime: 2020-11-07 14:38:02
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (17->11), mult. (9->8), div. (0->0), fcn. (17->6), ass. (0->7)
	t43 = cos(qJ(1));
	t42 = sin(qJ(1));
	t41 = qJ(2) + qJ(3);
	t40 = cos(t41);
	t39 = sin(t41);
	t38 = cos(qJ(2)) * pkin(2) + pkin(1);
	t1 = [t43 * t40, -t43 * t39, -t42, t43 * t38 + 0; t42 * t40, -t42 * t39, t43, t42 * t38 + 0; -t39, -t40, 0, -sin(qJ(2)) * pkin(2) + pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:38:02
	% EndTime: 2020-11-07 14:38:02
	% DurationCPUTime: 0.04s
	% Computational Cost: add. (13->9), mult. (8->6), div. (0->0), fcn. (12->6), ass. (0->5)
	t47 = cos(qJ(1));
	t46 = sin(qJ(1));
	t45 = qJ(2) + qJ(3);
	t44 = pkin(3) * cos(t45) + cos(qJ(2)) * pkin(2) + pkin(1);
	t1 = [t47, 0, -t46, t44 * t47 + 0; t46, 0, t47, t44 * t46 + 0; 0, -1, 0, -pkin(3) * sin(t45) - sin(qJ(2)) * pkin(2) + pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:38:02
	% EndTime: 2020-11-07 14:38:02
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (19->13), mult. (18->10), div. (0->0), fcn. (26->8), ass. (0->9)
	t52 = qJ(2) + qJ(3);
	t57 = pkin(3) * cos(t52) + cos(qJ(2)) * pkin(2) + pkin(1) + pkin(4);
	t56 = cos(qJ(1));
	t55 = cos(qJ(4));
	t54 = sin(qJ(1));
	t53 = sin(qJ(4));
	t49 = -t54 * t53 + t56 * t55;
	t48 = t56 * t53 + t54 * t55;
	t1 = [t49, -t48, 0, t57 * t56 + 0; t48, t49, 0, t57 * t54 + 0; 0, 0, 1, pkin(6) - pkin(3) * sin(t52) - sin(qJ(2)) * pkin(2) + pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end