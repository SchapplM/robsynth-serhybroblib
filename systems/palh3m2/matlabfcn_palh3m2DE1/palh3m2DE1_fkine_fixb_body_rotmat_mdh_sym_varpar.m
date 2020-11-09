% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh3m2DE1 (for one body)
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
% Datum: 2020-11-07 16:31
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh3m2DE1_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(4,1),uint8(0),zeros(18,1)}
assert(isreal(qJ) && all(size(qJ) == [4 1]), ...
  'palh3m2DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [4x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh3m2DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [18 1]), ...
  'palh3m2DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [18x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:31:43
	% EndTime: 2020-11-07 16:31:43
	% DurationCPUTime: 0.07s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:31:43
	% EndTime: 2020-11-07 16:31:43
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t155 = cos(qJ(1));
	t154 = sin(qJ(1));
	t1 = [t155, -t154, 0, 0; t154, t155, 0, 0; 0, 0, 1, pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:31:43
	% EndTime: 2020-11-07 16:31:43
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (6->6), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t159 = cos(qJ(1));
	t158 = cos(qJ(2));
	t157 = sin(qJ(1));
	t156 = sin(qJ(2));
	t1 = [t159 * t158, -t159 * t156, t157, t159 * pkin(12) + 0; t157 * t158, -t157 * t156, -t159, t157 * pkin(12) + 0; t156, t158, 0, pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:31:43
	% EndTime: 2020-11-07 16:31:43
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (13->9), mult. (21->12), div. (0->0), fcn. (35->6), ass. (0->10)
	t168 = cos(qJ(1));
	t167 = cos(qJ(2));
	t166 = cos(qJ(3));
	t165 = sin(qJ(1));
	t164 = sin(qJ(2));
	t163 = sin(qJ(3));
	t162 = pkin(1) * t167 + pkin(12);
	t161 = t163 * t167 + t166 * t164;
	t160 = t163 * t164 - t166 * t167;
	t1 = [t168 * t160, t168 * t161, t165, t162 * t168 + 0; t165 * t160, t165 * t161, -t168, t162 * t165 + 0; -t161, t160, 0, t164 * pkin(1) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:31:43
	% EndTime: 2020-11-07 16:31:43
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (45->16), mult. (54->20), div. (0->0), fcn. (80->12), ass. (0->19)
	t188 = pkin(4) * sin(qJ(3));
	t179 = sin(pkin(16));
	t180 = cos(pkin(16));
	t184 = sin(pkin(15));
	t187 = cos(pkin(15));
	t173 = t179 * t187 + t180 * t184;
	t174 = -t179 * t184 + t180 * t187;
	t178 = pkin(17) + pkin(18);
	t176 = sin(t178);
	t177 = cos(t178);
	t170 = t176 * t173 - t177 * t174;
	t186 = cos(qJ(1));
	t185 = cos(qJ(2));
	t183 = sin(qJ(1));
	t182 = sin(qJ(2));
	t175 = -pkin(4) * cos(qJ(3)) + pkin(1);
	t172 = t175 * t185 + t182 * t188 + pkin(12);
	t169 = t173 * t177 + t174 * t176;
	t1 = [t186 * t170, -t186 * t169, t183, t172 * t186 + 0; t183 * t170, -t183 * t169, -t186, t172 * t183 + 0; t169, t170, 0, t175 * t182 - t185 * t188 + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:31:43
	% EndTime: 2020-11-07 16:31:43
	% DurationCPUTime: 0.05s
	% Computational Cost: add. (92->27), mult. (138->42), div. (0->0), fcn. (178->14), ass. (0->27)
	t217 = pkin(4) * sin(qJ(3));
	t202 = sin(pkin(16));
	t203 = cos(pkin(16));
	t208 = sin(pkin(15));
	t212 = cos(pkin(15));
	t194 = t202 * t212 + t203 * t208;
	t195 = -t202 * t208 + t203 * t212;
	t201 = pkin(17) + pkin(18);
	t199 = sin(t201);
	t200 = cos(t201);
	t189 = t194 * t200 + t195 * t199;
	t216 = t194 * t199 - t200 * t195;
	t196 = t208 * pkin(8) + t212 * pkin(10);
	t197 = t212 * pkin(8) - t208 * pkin(10);
	t190 = t196 * t203 + t202 * t197;
	t191 = -t202 * t196 + t197 * t203;
	t198 = -pkin(4) * cos(qJ(3)) + pkin(1);
	t206 = sin(qJ(2));
	t210 = cos(qJ(2));
	t215 = t190 * t199 - t191 * t200 + t198 * t210 + t206 * t217 + pkin(12);
	t204 = sin(qJ(4));
	t214 = t204 * t216;
	t209 = cos(qJ(4));
	t213 = t216 * t209;
	t211 = cos(qJ(1));
	t207 = sin(qJ(1));
	t1 = [t207 * t204 + t211 * t213, t207 * t209 - t211 * t214, t211 * t189, t215 * t211 + 0; -t211 * t204 + t207 * t213, -t207 * t214 - t211 * t209, t207 * t189, t215 * t207 + 0; t209 * t189, -t189 * t204, -t216, t190 * t200 + t191 * t199 + t198 * t206 - t210 * t217 + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:31:43
	% EndTime: 2020-11-07 16:31:43
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (23->11), mult. (42->14), div. (0->0), fcn. (68->8), ass. (0->13)
	t224 = sin(pkin(15));
	t225 = sin(pkin(14));
	t228 = cos(pkin(15));
	t229 = cos(pkin(14));
	t220 = t229 * t224 - t225 * t228;
	t221 = t225 * t224 + t229 * t228;
	t222 = sin(qJ(2));
	t226 = cos(qJ(2));
	t230 = t226 * t220 + t222 * t221;
	t227 = cos(qJ(1));
	t223 = sin(qJ(1));
	t218 = -t220 * t222 + t221 * t226;
	t1 = [t227 * t218, -t227 * t230, t223, -t227 * pkin(6) + 0; t223 * t218, -t223 * t230, -t227, -t223 * pkin(6) + 0; t230, t218, 0, pkin(13) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 7
	% From fkine_7_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:31:43
	% EndTime: 2020-11-07 16:31:43
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (17->13), mult. (21->12), div. (0->0), fcn. (35->8), ass. (0->10)
	t239 = cos(pkin(15));
	t238 = cos(qJ(1));
	t237 = sin(pkin(15));
	t236 = sin(qJ(1));
	t235 = cos(pkin(18));
	t234 = sin(pkin(18));
	t233 = pkin(1) * cos(qJ(2)) + pkin(12);
	t232 = -t234 * t237 + t235 * t239;
	t231 = t234 * t239 + t235 * t237;
	t1 = [-t238 * t232, -t238 * t231, t236, t233 * t238 + 0; -t236 * t232, -t236 * t231, -t238, t233 * t236 + 0; t231, -t232, 0, sin(qJ(2)) * pkin(1) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 8
	% From fkine_8_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:31:43
	% EndTime: 2020-11-07 16:31:43
	% DurationCPUTime: 0.04s
	% Computational Cost: add. (29->17), mult. (39->18), div. (0->0), fcn. (50->12), ass. (0->15)
	t244 = sin(pkin(18));
	t246 = cos(pkin(18));
	t249 = sin(pkin(15));
	t251 = cos(pkin(15));
	t253 = t244 * t251 + t246 * t249;
	t252 = -t244 * t249 + t246 * t251;
	t250 = cos(qJ(1));
	t248 = sin(qJ(1));
	t247 = cos(pkin(17));
	t245 = sin(pkin(17));
	t243 = qJ(3) + qJ(2);
	t242 = cos(t243);
	t241 = sin(t243);
	t240 = pkin(1) * cos(qJ(2)) + pkin(12) + (t253 * t245 - t252 * t247) * pkin(3);
	t1 = [-t250 * t242, t250 * t241, t248, t240 * t250 + 0; -t248 * t242, t248 * t241, -t250, t240 * t248 + 0; -t241, -t242, 0, sin(qJ(2)) * pkin(1) + pkin(11) + 0 + (t252 * t245 + t253 * t247) * pkin(3); 0, 0, 0, 1;];
	Tc_mdh = t1;
end