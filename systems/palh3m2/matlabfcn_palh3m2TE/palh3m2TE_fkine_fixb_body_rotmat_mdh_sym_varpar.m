% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh3m2TE (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [4x1]
%   Generalized joint coordinates (joint angles)
% link_index [1x1 uint8]
%   index of the body frame to be returned (0=base).
% pkin [18x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[AB,BC,BE,BG,DC,DT2,EP,GH,GP,HW,OT1,T1A,T1T2,phi1,phi2,phi410,phi78,phi79]';
% 
% Output:
% Tc_mdh [4x4]
%   homogenous transformation matrices for the body frame of "link_index"

% Quelle: HybrDyn-Toolbox
% Datum: 2020-11-07 16:30
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh3m2TE_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(4,1),uint8(0),zeros(18,1)}
assert(isreal(qJ) && all(size(qJ) == [4 1]), ...
  'palh3m2TE_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [4x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh3m2TE_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [18 1]), ...
  'palh3m2TE_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [18x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:30:03
	% EndTime: 2020-11-07 16:30:03
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:30:03
	% EndTime: 2020-11-07 16:30:03
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t151 = cos(qJ(1));
	t150 = sin(qJ(1));
	t1 = [t151, -t150, 0, 0; t150, t151, 0, 0; 0, 0, 1, pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:30:03
	% EndTime: 2020-11-07 16:30:03
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (6->6), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t155 = cos(qJ(1));
	t154 = cos(qJ(2));
	t153 = sin(qJ(1));
	t152 = sin(qJ(2));
	t1 = [t155 * t154, -t155 * t152, t153, t155 * pkin(12) + 0; t153 * t154, -t153 * t152, -t155, t153 * pkin(12) + 0; t152, t154, 0, pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:30:03
	% EndTime: 2020-11-07 16:30:03
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (13->9), mult. (21->12), div. (0->0), fcn. (35->6), ass. (0->10)
	t164 = cos(qJ(1));
	t163 = cos(qJ(2));
	t162 = cos(qJ(3));
	t161 = sin(qJ(1));
	t160 = sin(qJ(2));
	t159 = sin(qJ(3));
	t158 = pkin(1) * t163 + pkin(12);
	t157 = t159 * t163 + t162 * t160;
	t156 = t159 * t160 - t162 * t163;
	t1 = [t164 * t156, t164 * t157, t161, t158 * t164 + 0; t161 * t156, t161 * t157, -t164, t158 * t161 + 0; -t157, t156, 0, t160 * pkin(1) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:30:03
	% EndTime: 2020-11-07 16:30:03
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (45->16), mult. (54->20), div. (0->0), fcn. (80->12), ass. (0->19)
	t184 = pkin(4) * sin(qJ(3));
	t175 = sin(pkin(16));
	t176 = cos(pkin(16));
	t180 = sin(pkin(15));
	t183 = cos(pkin(15));
	t169 = t175 * t183 + t176 * t180;
	t170 = -t175 * t180 + t176 * t183;
	t174 = pkin(17) + pkin(18);
	t172 = sin(t174);
	t173 = cos(t174);
	t166 = t172 * t169 - t173 * t170;
	t182 = cos(qJ(1));
	t181 = cos(qJ(2));
	t179 = sin(qJ(1));
	t178 = sin(qJ(2));
	t171 = -pkin(4) * cos(qJ(3)) + pkin(1);
	t168 = t171 * t181 + t178 * t184 + pkin(12);
	t165 = t169 * t173 + t170 * t172;
	t1 = [t182 * t166, -t165 * t182, t179, t168 * t182 + 0; t179 * t166, -t165 * t179, -t182, t168 * t179 + 0; t165, t166, 0, t171 * t178 - t181 * t184 + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:30:03
	% EndTime: 2020-11-07 16:30:03
	% DurationCPUTime: 0.11s
	% Computational Cost: add. (92->27), mult. (138->42), div. (0->0), fcn. (178->14), ass. (0->27)
	t212 = pkin(4) * sin(qJ(3));
	t197 = sin(pkin(16));
	t198 = cos(pkin(16));
	t203 = sin(pkin(15));
	t207 = cos(pkin(15));
	t189 = t197 * t207 + t198 * t203;
	t190 = -t197 * t203 + t198 * t207;
	t196 = pkin(17) + pkin(18);
	t194 = sin(t196);
	t195 = cos(t196);
	t211 = t189 * t194 - t195 * t190;
	t191 = t203 * pkin(8) + t207 * pkin(10);
	t192 = t207 * pkin(8) - t203 * pkin(10);
	t186 = t191 * t198 + t197 * t192;
	t187 = -t197 * t191 + t192 * t198;
	t193 = -pkin(4) * cos(qJ(3)) + pkin(1);
	t201 = sin(qJ(2));
	t205 = cos(qJ(2));
	t210 = t186 * t194 - t187 * t195 + t193 * t205 + t201 * t212 + pkin(12);
	t199 = sin(qJ(4));
	t209 = t199 * t211;
	t204 = cos(qJ(4));
	t208 = t211 * t204;
	t206 = cos(qJ(1));
	t202 = sin(qJ(1));
	t185 = t189 * t195 + t190 * t194;
	t1 = [t202 * t199 + t206 * t208, t202 * t204 - t206 * t209, t185 * t206, t210 * t206 + 0; -t206 * t199 + t202 * t208, -t202 * t209 - t206 * t204, t185 * t202, t210 * t202 + 0; t185 * t204, -t185 * t199, -t211, t186 * t195 + t187 * t194 + t193 * t201 - t205 * t212 + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:30:03
	% EndTime: 2020-11-07 16:30:03
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (23->11), mult. (42->14), div. (0->0), fcn. (68->8), ass. (0->13)
	t219 = sin(pkin(15));
	t220 = sin(pkin(14));
	t223 = cos(pkin(15));
	t224 = cos(pkin(14));
	t215 = t224 * t219 - t223 * t220;
	t216 = t220 * t219 + t224 * t223;
	t217 = sin(qJ(2));
	t221 = cos(qJ(2));
	t225 = t221 * t215 + t217 * t216;
	t222 = cos(qJ(1));
	t218 = sin(qJ(1));
	t213 = -t215 * t217 + t216 * t221;
	t1 = [t222 * t213, -t222 * t225, t218, -t222 * pkin(6) + 0; t218 * t213, -t218 * t225, -t222, -t218 * pkin(6) + 0; t225, t213, 0, pkin(13) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 7
	% From fkine_7_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:30:03
	% EndTime: 2020-11-07 16:30:03
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (17->13), mult. (21->12), div. (0->0), fcn. (35->8), ass. (0->10)
	t234 = cos(pkin(15));
	t233 = cos(qJ(1));
	t232 = sin(pkin(15));
	t231 = sin(qJ(1));
	t230 = cos(pkin(18));
	t229 = sin(pkin(18));
	t228 = pkin(1) * cos(qJ(2)) + pkin(12);
	t227 = -t229 * t232 + t230 * t234;
	t226 = t229 * t234 + t230 * t232;
	t1 = [-t233 * t227, -t233 * t226, t231, t228 * t233 + 0; -t231 * t227, -t231 * t226, -t233, t228 * t231 + 0; t226, -t227, 0, sin(qJ(2)) * pkin(1) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 8
	% From fkine_8_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:30:03
	% EndTime: 2020-11-07 16:30:03
	% DurationCPUTime: 0.04s
	% Computational Cost: add. (29->17), mult. (39->18), div. (0->0), fcn. (50->12), ass. (0->15)
	t239 = sin(pkin(18));
	t241 = cos(pkin(18));
	t244 = sin(pkin(15));
	t246 = cos(pkin(15));
	t248 = t239 * t246 + t241 * t244;
	t247 = -t239 * t244 + t241 * t246;
	t245 = cos(qJ(1));
	t243 = sin(qJ(1));
	t242 = cos(pkin(17));
	t240 = sin(pkin(17));
	t238 = qJ(3) + qJ(2);
	t237 = cos(t238);
	t236 = sin(t238);
	t235 = pkin(1) * cos(qJ(2)) + pkin(12) + (t248 * t240 - t247 * t242) * pkin(3);
	t1 = [-t245 * t237, t245 * t236, t243, t235 * t245 + 0; -t243 * t237, t243 * t236, -t245, t235 * t243 + 0; -t236, -t237, 0, sin(qJ(2)) * pkin(1) + pkin(11) + 0 + (t247 * t240 + t248 * t242) * pkin(3); 0, 0, 0, 1;];
	Tc_mdh = t1;
end