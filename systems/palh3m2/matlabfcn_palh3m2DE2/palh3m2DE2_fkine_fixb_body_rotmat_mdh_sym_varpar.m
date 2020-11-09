% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh3m2DE2 (for one body)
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
% Datum: 2020-11-07 16:34
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh3m2DE2_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(4,1),uint8(0),zeros(18,1)}
assert(isreal(qJ) && all(size(qJ) == [4 1]), ...
  'palh3m2DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [4x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh3m2DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [18 1]), ...
  'palh3m2DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [18x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:33:25
	% EndTime: 2020-11-07 16:33:25
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:33:25
	% EndTime: 2020-11-07 16:33:25
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t170 = cos(qJ(1));
	t169 = sin(qJ(1));
	t1 = [t170, -t169, 0, 0; t169, t170, 0, 0; 0, 0, 1, pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:33:25
	% EndTime: 2020-11-07 16:33:25
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (6->6), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t174 = cos(qJ(1));
	t173 = cos(qJ(2));
	t172 = sin(qJ(1));
	t171 = sin(qJ(2));
	t1 = [t174 * t173, -t174 * t171, t172, t174 * pkin(12) + 0; t172 * t173, -t172 * t171, -t174, t172 * pkin(12) + 0; t171, t173, 0, pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:33:25
	% EndTime: 2020-11-07 16:33:25
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (17->11), mult. (9->8), div. (0->0), fcn. (17->6), ass. (0->7)
	t180 = cos(qJ(1));
	t179 = sin(qJ(1));
	t178 = qJ(2) + qJ(3);
	t177 = cos(t178);
	t176 = sin(t178);
	t175 = cos(qJ(2)) * pkin(1) + pkin(12);
	t1 = [-t180 * t177, t180 * t176, t179, t180 * t175 + 0; -t179 * t177, t179 * t176, -t180, t179 * t175 + 0; -t176, -t177, 0, sin(qJ(2)) * pkin(1) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:33:25
	% EndTime: 2020-11-07 16:33:25
	% DurationCPUTime: 0.15s
	% Computational Cost: add. (233->23), mult. (374->26), div. (0->0), fcn. (580->17), ass. (0->25)
	t194 = qJ(2) + qJ(3);
	t202 = cos(qJ(2));
	t206 = t202 * pkin(1) - pkin(4) * cos(t194) + pkin(12);
	t195 = sin(pkin(16));
	t196 = cos(pkin(16));
	t200 = sin(pkin(15));
	t204 = cos(pkin(15));
	t187 = t195 * t204 + t196 * t200;
	t188 = -t195 * t200 + t196 * t204;
	t197 = sin(qJ(3));
	t201 = cos(qJ(3));
	t185 = t187 * t201 + t197 * t188;
	t186 = -t197 * t187 + t188 * t201;
	t198 = sin(qJ(2));
	t205 = t185 * t202 + t198 * t186;
	t203 = cos(qJ(1));
	t199 = sin(qJ(1));
	t193 = pkin(17) + pkin(18);
	t191 = cos(t193);
	t190 = sin(t193);
	t184 = -t198 * t185 + t186 * t202;
	t183 = atan2(-t184 * t190 - t205 * t191, t184 * t191 - t190 * t205) + t194;
	t182 = cos(t183);
	t181 = sin(t183);
	t1 = [-t203 * t182, t203 * t181, t199, t206 * t203 + 0; -t199 * t182, t199 * t181, -t203, t206 * t199 + 0; -t181, -t182, 0, -pkin(4) * sin(t194) + t198 * pkin(1) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:33:25
	% EndTime: 2020-11-07 16:33:26
	% DurationCPUTime: 0.10s
	% Computational Cost: add. (505->50), mult. (594->56), div. (0->0), fcn. (918->35), ass. (0->42)
	t228 = pkin(17) + pkin(18);
	t244 = qJ(2) + qJ(3);
	t223 = pkin(16) + pkin(15) + t228 + t244;
	t219 = atan2(-sin(t223), cos(t223)) + t244;
	t217 = qJ(1) + t219;
	t250 = -sin(t217) / 0.2e1;
	t218 = -qJ(1) + t219;
	t249 = -cos(t218) / 0.2e1;
	t233 = sin(qJ(4));
	t236 = sin(qJ(1));
	t248 = t236 * t233;
	t238 = cos(qJ(4));
	t247 = t236 * t238;
	t241 = cos(qJ(1));
	t246 = t241 * t233;
	t245 = t241 * t238;
	t231 = sin(pkin(16));
	t232 = cos(pkin(16));
	t237 = sin(pkin(15));
	t242 = cos(pkin(15));
	t221 = t231 * t242 + t232 * t237;
	t222 = -t231 * t237 + t232 * t242;
	t234 = sin(qJ(3));
	t239 = cos(qJ(3));
	t211 = t221 * t239 + t234 * t222;
	t212 = -t234 * t221 + t222 * t239;
	t235 = sin(qJ(2));
	t240 = cos(qJ(2));
	t243 = t211 * t240 + t235 * t212;
	t230 = qJ(1) - qJ(2);
	t229 = qJ(1) + qJ(2);
	t227 = qJ(1) - t244;
	t226 = qJ(1) + t244;
	t225 = cos(t228);
	t224 = sin(t228);
	t215 = cos(t217);
	t214 = sin(t218);
	t210 = -t235 * t211 + t212 * t240;
	t209 = atan2(-t210 * t224 - t243 * t225, t210 * t225 - t224 * t243) + t244;
	t208 = cos(t209);
	t207 = sin(t209);
	t1 = [-t208 * t245 + t248, t208 * t246 + t247, -t241 * t207, t241 * pkin(12) + 0 + (t250 - t214 / 0.2e1) * pkin(10) + (t249 - t215 / 0.2e1) * pkin(8) + (-cos(t227) / 0.2e1 - cos(t226) / 0.2e1) * pkin(4) + (cos(t230) / 0.2e1 + cos(t229) / 0.2e1) * pkin(1); -t208 * t247 - t246, t208 * t248 - t245, -t236 * t207, t236 * pkin(12) + 0 + (t249 + t215 / 0.2e1) * pkin(10) + (t250 + t214 / 0.2e1) * pkin(8) + (-sin(t226) / 0.2e1 - sin(t227) / 0.2e1) * pkin(4) + (sin(t229) / 0.2e1 + sin(t230) / 0.2e1) * pkin(1); -t207 * t238, t207 * t233, t208, -sin(t219) * pkin(8) + cos(t219) * pkin(10) - pkin(4) * sin(t244) + t235 * pkin(1) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:33:26
	% EndTime: 2020-11-07 16:33:26
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (25->11), mult. (42->14), div. (0->0), fcn. (68->8), ass. (0->13)
	t258 = sin(pkin(15));
	t259 = sin(pkin(14));
	t262 = cos(pkin(15));
	t263 = cos(pkin(14));
	t254 = t263 * t258 - t259 * t262;
	t255 = t259 * t258 + t263 * t262;
	t256 = sin(qJ(2));
	t260 = cos(qJ(2));
	t252 = -t256 * t254 + t255 * t260;
	t261 = cos(qJ(1));
	t257 = sin(qJ(1));
	t251 = t260 * t254 + t256 * t255;
	t1 = [t252 * t261, -t261 * t251, t257, -t261 * pkin(6) + 0; t257 * t252, -t251 * t257, -t261, -t257 * pkin(6) + 0; t251, t252, 0, pkin(13) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 7
	% From fkine_7_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:33:26
	% EndTime: 2020-11-07 16:33:26
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (51->13), mult. (81->16), div. (0->0), fcn. (143->11), ass. (0->15)
	t277 = cos(pkin(15));
	t276 = cos(qJ(1));
	t275 = cos(qJ(2));
	t274 = sin(pkin(15));
	t273 = sin(qJ(1));
	t272 = sin(qJ(2));
	t271 = cos(pkin(18));
	t270 = sin(pkin(18));
	t269 = t275 * pkin(1) + pkin(12);
	t268 = -t274 * t270 + t277 * t271;
	t267 = t277 * t270 + t274 * t271;
	t266 = qJ(2) + atan2(t275 * t267 + t272 * t268, t272 * t267 - t275 * t268);
	t265 = cos(t266);
	t264 = sin(t266);
	t1 = [t276 * t265, -t276 * t264, t273, t276 * t269 + 0; t273 * t265, -t273 * t264, -t276, t273 * t269 + 0; t264, t265, 0, t272 * pkin(1) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 8
	% From fkine_8_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:33:26
	% EndTime: 2020-11-07 16:33:26
	% DurationCPUTime: 0.06s
	% Computational Cost: add. (201->27), mult. (290->30), div. (0->0), fcn. (481->18), ass. (0->25)
	t293 = sin(pkin(18));
	t294 = cos(pkin(18));
	t298 = sin(pkin(15));
	t302 = cos(pkin(15));
	t285 = t302 * t293 + t298 * t294;
	t286 = -t298 * t293 + t302 * t294;
	t296 = sin(qJ(2));
	t300 = cos(qJ(2));
	t282 = -atan2(t300 * t285 + t296 * t286, t296 * t285 - t300 * t286) + pkin(17) - qJ(2);
	t304 = pkin(3) * cos(t282) + t300 * pkin(1) + pkin(12);
	t295 = sin(qJ(3));
	t299 = cos(qJ(3));
	t287 = t302 * t295 + t298 * t299;
	t288 = -t298 * t295 + t302 * t299;
	t303 = t287 * t300 + t296 * t288;
	t301 = cos(qJ(1));
	t297 = sin(qJ(1));
	t292 = pkin(17) + pkin(18);
	t291 = cos(t292);
	t290 = sin(t292);
	t284 = t296 * t287 - t288 * t300;
	t280 = -atan2(t290 * t284 - t303 * t291, t284 * t291 + t290 * t303) + t282;
	t279 = cos(t280);
	t278 = sin(t280);
	t1 = [-t301 * t279, -t301 * t278, t297, t304 * t301 + 0; -t297 * t279, -t297 * t278, -t301, t304 * t297 + 0; t278, -t279, 0, -pkin(3) * sin(t282) + t296 * pkin(1) + pkin(11) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end