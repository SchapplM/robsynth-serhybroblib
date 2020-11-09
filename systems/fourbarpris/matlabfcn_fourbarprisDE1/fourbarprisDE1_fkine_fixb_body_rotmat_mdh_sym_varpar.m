% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% fourbarprisDE1 (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [1x1]
%   Generalized joint coordinates (joint angles)
% link_index [1x1 uint8]
%   index of the body frame to be returned (0=base).
% pkin [3x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[GK,GP,HP]';
% 
% Output:
% Tc_mdh [4x4]
%   homogenous transformation matrices for the body frame of "link_index"

% Quelle: HybrDyn-Toolbox
% Datum: 2020-11-07 12:32
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = fourbarprisDE1_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(1,1),uint8(0),zeros(3,1)}
assert(isreal(qJ) && all(size(qJ) == [1 1]), ...
  'fourbarprisDE1_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [1x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'fourbarprisDE1_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [3 1]), ...
  'fourbarprisDE1_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [3x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:32:02
	% EndTime: 2020-11-07 12:32:02
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:32:02
	% EndTime: 2020-11-07 12:32:02
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (39->13), mult. (24->13), div. (8->2), fcn. (4->2), ass. (0->8)
	t63 = qJ(1) + pkin(3);
	t64 = 0.1e1 / t63 / pkin(1);
	t62 = (-pkin(2) - t63);
	t61 = (-pkin(2) + t63);
	t60 = t64 / 0.2e1;
	t57 = (-pkin(1) ^ 2 + pkin(2) ^ 2 - qJ(1) ^ 2 + (-2 * qJ(1) - pkin(3)) * pkin(3)) * t60;
	t56 = sqrt(-((pkin(1) + t62) * (pkin(1) + t61) * (pkin(1) - t61) * (pkin(1) - t62)));
	t1 = [t57, t56 * t60, 0, pkin(1) + 0; -t56 * t64 / 0.2e1, t57, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:32:02
	% EndTime: 2020-11-07 12:32:02
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (60->15), mult. (38->14), div. (12->2), fcn. (6->2), ass. (0->9)
	t74 = qJ(1) + pkin(3);
	t75 = 0.1e1 / t74 / pkin(1);
	t73 = (-pkin(2) - t74);
	t72 = (-pkin(2) + t74);
	t71 = -t75 / 0.2e1;
	t67 = -pkin(1) ^ 2 + pkin(2) ^ 2 - qJ(1) ^ 2 + (-2 * qJ(1) - pkin(3)) * pkin(3);
	t70 = t67 * t75 / 0.2e1;
	t65 = sqrt(-((pkin(1) + t73) * (pkin(1) + t72) * (pkin(1) - t72) * (pkin(1) - t73))) * t71;
	t1 = [t65, 0, t70, qJ(1) * t70 + pkin(1) + 0; t67 * t71, 0, t65, qJ(1) * t65 + 0; 0, -1, 0, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:32:02
	% EndTime: 2020-11-07 12:32:02
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (34->12), mult. (24->13), div. (8->2), fcn. (4->2), ass. (0->8)
	t84 = 0.1e1 / pkin(2) / pkin(1);
	t83 = -qJ(1) - pkin(3);
	t82 = (-pkin(2) + t83);
	t81 = (-pkin(2) - t83);
	t80 = t84 / 0.2e1;
	t77 = (pkin(1) ^ 2 + pkin(2) ^ 2 - qJ(1) ^ 2 + (-2 * qJ(1) - pkin(3)) * pkin(3)) * t80;
	t76 = sqrt(-((pkin(1) + t82) * (pkin(1) + t81) * (pkin(1) - t81) * (pkin(1) - t82)));
	t1 = [t77, t76 * t80, 0, 0; -t76 * t84 / 0.2e1, t77, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end