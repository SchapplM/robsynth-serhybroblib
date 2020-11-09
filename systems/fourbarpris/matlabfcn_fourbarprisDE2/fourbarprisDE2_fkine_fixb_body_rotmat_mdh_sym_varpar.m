% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% fourbarprisDE2 (for one body)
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
% Datum: 2020-11-07 12:33
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = fourbarprisDE2_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(1,1),uint8(0),zeros(3,1)}
assert(isreal(qJ) && all(size(qJ) == [1 1]), ...
  'fourbarprisDE2_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [1x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'fourbarprisDE2_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [3 1]), ...
  'fourbarprisDE2_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [3x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:33:30
	% EndTime: 2020-11-07 12:33:30
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:33:30
	% EndTime: 2020-11-07 12:33:30
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (39->13), mult. (24->13), div. (8->2), fcn. (4->2), ass. (0->8)
	t76 = qJ(1) + pkin(3);
	t77 = 0.1e1 / t76 / pkin(1);
	t75 = (-pkin(2) - t76);
	t74 = (-pkin(2) + t76);
	t73 = t77 / 0.2e1;
	t70 = (-pkin(1) ^ 2 + pkin(2) ^ 2 - qJ(1) ^ 2 + (-2 * qJ(1) - pkin(3)) * pkin(3)) * t73;
	t69 = sqrt(-((pkin(1) + t75) * (pkin(1) + t74) * (pkin(1) - t74) * (pkin(1) - t75)));
	t1 = [t70, t69 * t73, 0, pkin(1) + 0; -t69 * t77 / 0.2e1, t70, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:33:30
	% EndTime: 2020-11-07 12:33:30
	% DurationCPUTime: 0.04s
	% Computational Cost: add. (62->18), mult. (48->24), div. (12->2), fcn. (6->2), ass. (0->15)
	t97 = 2 * pkin(3);
	t83 = (qJ(1) ^ 2);
	t96 = -pkin(2) ^ 2 + pkin(3) ^ 2 + t83;
	t95 = 2 * pkin(1);
	t82 = qJ(1) + pkin(3);
	t94 = 1 / t82 / pkin(1);
	t92 = -pkin(2) - t82;
	t91 = -pkin(2) + t82;
	t90 = -t94 / 0.2e1;
	t89 = t94 / 0.2e1;
	t86 = pkin(1) ^ 2;
	t80 = qJ(1) * t97 + t86 + t96;
	t79 = sqrt(-((pkin(1) + t92) * (pkin(1) + t91) * (pkin(1) - t91) * (pkin(1) - t92)));
	t78 = t79 * t90;
	t1 = [t78, 0, t80 * t90, ((-t83 + pkin(1) * (pkin(1) + 0)) * t97 + (0 * t95 + t86 - t96) * qJ(1)) * t89; t80 * t89, 0, t78, ((0 * t82 * t95) - t79 * qJ(1)) * t89; 0, -1, 0, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:33:30
	% EndTime: 2020-11-07 12:33:30
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (34->12), mult. (24->13), div. (8->2), fcn. (4->2), ass. (0->8)
	t106 = -pkin(3) - qJ(1);
	t105 = 0.1e1 / pkin(2) / pkin(1);
	t104 = (-pkin(2) + t106);
	t103 = (-pkin(2) - t106);
	t102 = t105 / 0.2e1;
	t99 = (pkin(1) ^ 2 + pkin(2) ^ 2 - qJ(1) ^ 2 + (-2 * qJ(1) - pkin(3)) * pkin(3)) * t102;
	t98 = sqrt(-((pkin(1) + t104) * (pkin(1) + t103) * (pkin(1) - t103) * (pkin(1) - t104)));
	t1 = [t99, t98 * t102, 0, 0; -t98 * t105 / 0.2e1, t99, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end