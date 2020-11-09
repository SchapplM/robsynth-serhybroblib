% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% fourbar1turnOL (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [5x1]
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
% Datum: 2020-11-07 12:28
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = fourbar1turnOL_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(5,1),uint8(0),zeros(5,1)}
assert(isreal(qJ) && all(size(qJ) == [5 1]), ...
  'fourbar1turnOL_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [5x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'fourbar1turnOL_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [5 1]), ...
  'fourbar1turnOL_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [5x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:28:33
	% EndTime: 2020-11-07 12:28:33
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:28:33
	% EndTime: 2020-11-07 12:28:33
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t35 = cos(qJ(1));
	t34 = sin(qJ(1));
	t1 = [t35, -t34, 0, 0; t34, t35, 0, 0; 0, 0, 1, pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:28:33
	% EndTime: 2020-11-07 12:28:33
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (4->4), mult. (4->4), div. (0->0), fcn. (12->4), ass. (0->5)
	t39 = cos(qJ(1));
	t38 = cos(qJ(2));
	t37 = sin(qJ(1));
	t36 = sin(qJ(2));
	t1 = [t39 * t38, -t39 * t36, t37, 0; t37 * t38, -t37 * t36, -t39, 0; t36, t38, 0, pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:28:33
	% EndTime: 2020-11-07 12:28:33
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (15->10), mult. (9->8), div. (0->0), fcn. (17->6), ass. (0->7)
	t46 = cos(qJ(2)) * pkin(2);
	t45 = cos(qJ(1));
	t43 = sin(qJ(1));
	t42 = qJ(2) + qJ(3);
	t41 = cos(t42);
	t40 = sin(t42);
	t1 = [-t45 * t41, t45 * t40, t43, t45 * t46 + 0; -t43 * t41, t43 * t40, -t45, t43 * t46 + 0; -t40, -t41, 0, sin(qJ(2)) * pkin(2) + pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:28:33
	% EndTime: 2020-11-07 12:28:33
	% DurationCPUTime: 0.05s
	% Computational Cost: add. (6->6), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t50 = cos(qJ(1));
	t49 = cos(qJ(4));
	t48 = sin(qJ(1));
	t47 = sin(qJ(4));
	t1 = [t50 * t49, -t50 * t47, t48, pkin(1) * t50 + 0; t48 * t49, -t48 * t47, -t50, pkin(1) * t48 + 0; t47, t49, 0, pkin(5) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end