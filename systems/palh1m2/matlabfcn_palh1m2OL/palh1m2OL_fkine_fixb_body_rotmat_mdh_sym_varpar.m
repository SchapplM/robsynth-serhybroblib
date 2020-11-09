% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh1m2OL (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [13x1]
%   Generalized joint coordinates (joint angles)
% link_index [1x1 uint8]
%   index of the body frame to be returned (0=base).
% pkin [20x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[AB,AM,BC,BE,BG,BL,DC,EP,GH,GP,HW,ML,OT2,T1D,T2A,T2T1,phi312,phi413,phi710,phi711]';
% 
% Output:
% Tc_mdh [4x4]
%   homogenous transformation matrices for the body frame of "link_index"

% Quelle: HybrDyn-Toolbox
% Datum: 2020-11-07 14:35
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh1m2OL_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(13,1),uint8(0),zeros(20,1)}
assert(isreal(qJ) && all(size(qJ) == [13 1]), ...
  'palh1m2OL_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [13x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh1m2OL_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [20 1]), ...
  'palh1m2OL_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [20x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:35:41
	% EndTime: 2020-11-07 14:35:41
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:35:41
	% EndTime: 2020-11-07 14:35:41
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t132 = cos(qJ(1));
	t131 = sin(qJ(1));
	t1 = [t132, -t131, 0, 0; t131, t132, 0, 0; 0, 0, 1, pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:35:41
	% EndTime: 2020-11-07 14:35:41
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (9->9), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t136 = cos(qJ(1));
	t135 = cos(qJ(2));
	t134 = sin(qJ(1));
	t133 = sin(qJ(2));
	t1 = [-t136 * t133, -t136 * t135, t134, t136 * pkin(15) + 0; -t134 * t133, -t134 * t135, -t136, t134 * pkin(15) + 0; t135, -t133, 0, pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:35:41
	% EndTime: 2020-11-07 14:35:41
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (15->9), mult. (9->8), div. (0->0), fcn. (17->6), ass. (0->7)
	t142 = cos(qJ(1));
	t141 = sin(qJ(1));
	t140 = qJ(2) + qJ(3);
	t139 = cos(t140);
	t138 = sin(t140);
	t137 = -sin(qJ(2)) * pkin(1) + pkin(15);
	t1 = [t142 * t139, -t142 * t138, t141, t142 * t137 + 0; t141 * t139, -t141 * t138, -t142, t141 * t137 + 0; t138, t139, 0, cos(qJ(2)) * pkin(1) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:35:41
	% EndTime: 2020-11-07 14:35:41
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (27->12), mult. (12->10), div. (0->0), fcn. (20->8), ass. (0->8)
	t147 = qJ(2) + qJ(3);
	t149 = cos(qJ(1));
	t148 = sin(qJ(1));
	t146 = qJ(4) + t147;
	t145 = cos(t146);
	t144 = sin(t146);
	t143 = pkin(5) * cos(t147) - sin(qJ(2)) * pkin(1) + pkin(15);
	t1 = [t149 * t145, -t149 * t144, t148, t149 * t143 + 0; t148 * t145, -t148 * t144, -t149, t148 * t143 + 0; t144, t145, 0, pkin(5) * sin(t147) + cos(qJ(2)) * pkin(1) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:35:41
	% EndTime: 2020-11-07 14:35:41
	% DurationCPUTime: 0.08s
	% Computational Cost: add. (54->19), mult. (34->22), div. (0->0), fcn. (47->10), ass. (0->14)
	t155 = sin(qJ(5));
	t156 = sin(qJ(1));
	t163 = t156 * t155;
	t157 = cos(qJ(5));
	t162 = t156 * t157;
	t158 = cos(qJ(1));
	t161 = t158 * t155;
	t160 = t158 * t157;
	t154 = qJ(2) + qJ(3);
	t153 = qJ(4) + t154;
	t151 = sin(t153);
	t152 = cos(t153);
	t159 = pkin(9) * t152 + pkin(11) * t151 + pkin(5) * cos(t154) - sin(qJ(2)) * pkin(1) + pkin(15);
	t1 = [t152 * t160 + t163, -t152 * t161 + t162, t158 * t151, t159 * t158 + 0; t152 * t162 - t161, -t152 * t163 - t160, t156 * t151, t159 * t156 + 0; t151 * t157, -t151 * t155, -t152, t151 * pkin(9) - t152 * pkin(11) + pkin(5) * sin(t154) + cos(qJ(2)) * pkin(1) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:35:41
	% EndTime: 2020-11-07 14:35:41
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (7->7), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t167 = cos(qJ(1));
	t166 = cos(qJ(6));
	t165 = sin(qJ(1));
	t164 = sin(qJ(6));
	t1 = [t167 * t166, -t167 * t164, t165, -t167 * pkin(14) + 0; t165 * t166, -t165 * t164, -t167, -t165 * pkin(14) + 0; t164, t166, 0, -pkin(16) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 7
	% From fkine_7_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:35:41
	% EndTime: 2020-11-07 14:35:41
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (18->12), mult. (9->8), div. (0->0), fcn. (17->6), ass. (0->7)
	t173 = cos(qJ(1));
	t172 = sin(qJ(1));
	t171 = qJ(2) + qJ(7);
	t170 = cos(t171);
	t169 = sin(t171);
	t168 = -sin(qJ(2)) * pkin(1) + pkin(15);
	t1 = [-t173 * t169, -t173 * t170, t172, t173 * t168 + 0; -t172 * t169, -t172 * t170, -t173, t172 * t168 + 0; t170, -t169, 0, cos(qJ(2)) * pkin(1) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 8
	% From fkine_8_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:35:41
	% EndTime: 2020-11-07 14:35:41
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (15->10), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->6)
	t178 = cos(qJ(1));
	t177 = sin(qJ(1));
	t176 = qJ(2) + qJ(8);
	t175 = cos(t176);
	t174 = sin(t176);
	t1 = [-t178 * t174, -t178 * t175, t177, t178 * pkin(15) + 0; -t177 * t174, -t177 * t175, -t178, t177 * pkin(15) + 0; t175, -t174, 0, pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 9
	% From fkine_9_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:35:41
	% EndTime: 2020-11-07 14:35:41
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (23->9), mult. (9->8), div. (0->0), fcn. (17->6), ass. (0->8)
	t183 = qJ(2) + qJ(8);
	t185 = cos(qJ(1));
	t184 = sin(qJ(1));
	t182 = qJ(9) + t183;
	t181 = cos(t182);
	t180 = sin(t182);
	t179 = -pkin(2) * sin(t183) + pkin(15);
	t1 = [t185 * t180, t185 * t181, t184, t185 * t179 + 0; t184 * t180, t184 * t181, -t185, t184 * t179 + 0; -t181, t180, 0, pkin(2) * cos(t183) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 10
	% From fkine_10_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:35:41
	% EndTime: 2020-11-07 14:35:41
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (38->14), mult. (12->10), div. (0->0), fcn. (20->8), ass. (0->8)
	t190 = pkin(19) - qJ(7) - qJ(2);
	t192 = cos(qJ(1));
	t191 = sin(qJ(1));
	t189 = -qJ(10) + t190;
	t188 = cos(t189);
	t187 = sin(t189);
	t186 = pkin(4) * sin(t190) - sin(qJ(2)) * pkin(1) + pkin(15);
	t1 = [-t192 * t187, t192 * t188, t191, t192 * t186 + 0; -t191 * t187, t191 * t188, -t192, t191 * t186 + 0; -t188, -t187, 0, pkin(4) * cos(t190) + cos(qJ(2)) * pkin(1) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end