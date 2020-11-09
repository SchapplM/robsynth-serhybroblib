% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh1m2DE1 (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [4x1]
%   Generalized joint coordinates (joint angles)
% link_index [1x1 uint8]
%   index of the body frame to be returned (0=base).
% pkin [22x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[AB,AM,BC,BE,BG,BL,DC,EP,GH,GP,HW,ML,OT2,T1D,T2A,T2T1,phi1,phi2,phi312,phi413,phi710,phi711]';
% 
% Output:
% Tc_mdh [4x4]
%   homogenous transformation matrices for the body frame of "link_index"

% Quelle: HybrDyn-Toolbox
% Datum: 2020-11-07 14:31
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh1m2DE1_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(4,1),uint8(0),zeros(22,1)}
assert(isreal(qJ) && all(size(qJ) == [4 1]), ...
  'palh1m2DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [4x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh1m2DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [22 1]), ...
  'palh1m2DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [22x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:31:42
	% EndTime: 2020-11-07 14:31:42
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:31:42
	% EndTime: 2020-11-07 14:31:42
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t175 = cos(qJ(1));
	t174 = sin(qJ(1));
	t1 = [t175, -t174, 0, 0; t174, t175, 0, 0; 0, 0, 1, pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:31:42
	% EndTime: 2020-11-07 14:31:42
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (9->9), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t179 = cos(qJ(1));
	t178 = cos(qJ(2));
	t177 = sin(qJ(1));
	t176 = sin(qJ(2));
	t1 = [-t179 * t176, -t179 * t178, t177, t179 * pkin(15) + 0; -t177 * t176, -t177 * t178, -t179, t177 * pkin(15) + 0; t178, -t176, 0, pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:31:42
	% EndTime: 2020-11-07 14:31:42
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (15->10), mult. (21->12), div. (0->0), fcn. (35->6), ass. (0->10)
	t188 = cos(qJ(1));
	t187 = cos(qJ(2));
	t186 = cos(qJ(3));
	t185 = sin(qJ(1));
	t184 = sin(qJ(2));
	t183 = sin(qJ(3));
	t182 = -pkin(1) * t184 + pkin(15);
	t181 = t187 * t183 + t186 * t184;
	t180 = -t184 * t183 + t186 * t187;
	t1 = [t188 * t180, -t188 * t181, t185, t182 * t188 + 0; t185 * t180, -t185 * t181, -t188, t182 * t185 + 0; t181, t180, 0, t187 * pkin(1) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:31:42
	% EndTime: 2020-11-07 14:31:42
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (47->19), mult. (54->20), div. (0->0), fcn. (80->12), ass. (0->19)
	t208 = cos(pkin(18));
	t207 = pkin(5) * cos(qJ(3));
	t206 = sin(pkin(20));
	t199 = cos(pkin(20));
	t202 = sin(pkin(18));
	t192 = t202 * t199 - t208 * t206;
	t193 = t208 * t199 + t202 * t206;
	t198 = pkin(22) + pkin(21);
	t196 = sin(t198);
	t197 = cos(t198);
	t189 = t192 * t196 + t197 * t193;
	t205 = cos(qJ(1));
	t204 = cos(qJ(2));
	t201 = sin(qJ(1));
	t200 = sin(qJ(2));
	t195 = sin(qJ(3)) * pkin(5) + pkin(1);
	t191 = -t195 * t200 + t204 * t207 + pkin(15);
	t190 = -t192 * t197 + t196 * t193;
	t1 = [-t205 * t189, -t205 * t190, t201, t191 * t205 + 0; -t201 * t189, -t201 * t190, -t205, t191 * t201 + 0; t190, -t189, 0, t195 * t204 + t200 * t207 + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:31:42
	% EndTime: 2020-11-07 14:31:42
	% DurationCPUTime: 0.05s
	% Computational Cost: add. (92->26), mult. (138->42), div. (0->0), fcn. (178->14), ass. (0->27)
	t236 = pkin(5) * cos(qJ(3));
	t221 = sin(pkin(20));
	t222 = cos(pkin(20));
	t226 = sin(pkin(18));
	t231 = cos(pkin(18));
	t213 = -t231 * t221 + t226 * t222;
	t214 = t226 * t221 + t231 * t222;
	t220 = pkin(22) + pkin(21);
	t218 = sin(t220);
	t219 = cos(t220);
	t235 = t213 * t218 + t219 * t214;
	t215 = -t226 * pkin(9) + t231 * pkin(11);
	t216 = t231 * pkin(9) + t226 * pkin(11);
	t210 = t215 * t222 + t221 * t216;
	t211 = -t221 * t215 + t216 * t222;
	t217 = sin(qJ(3)) * pkin(5) + pkin(1);
	t224 = sin(qJ(2));
	t229 = cos(qJ(2));
	t234 = t210 * t218 - t211 * t219 - t217 * t224 + t229 * t236 + pkin(15);
	t223 = sin(qJ(4));
	t233 = t223 * t235;
	t227 = cos(qJ(4));
	t232 = t235 * t227;
	t230 = cos(qJ(1));
	t225 = sin(qJ(1));
	t209 = -t213 * t219 + t218 * t214;
	t1 = [t225 * t223 - t230 * t232, t225 * t227 + t230 * t233, t230 * t209, t234 * t230 + 0; -t230 * t223 - t225 * t232, t225 * t233 - t230 * t227, t225 * t209, t234 * t225 + 0; t209 * t227, -t209 * t223, t235, t210 * t219 + t211 * t218 + t217 * t229 + t224 * t236 + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:31:42
	% EndTime: 2020-11-07 14:31:42
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (23->11), mult. (42->14), div. (0->0), fcn. (68->8), ass. (0->13)
	t243 = sin(pkin(18));
	t244 = sin(pkin(17));
	t247 = cos(pkin(18));
	t248 = cos(pkin(17));
	t239 = t243 * t248 - t247 * t244;
	t240 = t244 * t243 + t248 * t247;
	t241 = sin(qJ(2));
	t245 = cos(qJ(2));
	t249 = t241 * t239 + t240 * t245;
	t246 = cos(qJ(1));
	t242 = sin(qJ(1));
	t238 = t239 * t245 - t240 * t241;
	t1 = [t246 * t238, -t246 * t249, t242, -t246 * pkin(14) + 0; t242 * t238, -t242 * t249, -t246, -t242 * pkin(14) + 0; t249, t238, 0, -pkin(16) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 7
	% From fkine_7_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:31:42
	% EndTime: 2020-11-07 14:31:42
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (17->10), mult. (21->12), div. (0->0), fcn. (35->8), ass. (0->10)
	t260 = cos(pkin(18));
	t259 = sin(pkin(18));
	t258 = cos(pkin(22));
	t257 = sin(pkin(22));
	t256 = cos(qJ(1));
	t255 = sin(qJ(1));
	t254 = -pkin(1) * sin(qJ(2)) + pkin(15);
	t251 = t260 * t257 - t259 * t258;
	t250 = -t259 * t257 - t258 * t260;
	t1 = [t256 * t250, -t256 * t251, t255, t254 * t256 + 0; t255 * t250, -t255 * t251, -t256, t254 * t255 + 0; t251, t250, 0, cos(qJ(2)) * pkin(1) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 8
	% From fkine_8_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:31:42
	% EndTime: 2020-11-07 14:31:42
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (25->15), mult. (42->20), div. (0->0), fcn. (68->8), ass. (0->13)
	t266 = sin(pkin(19));
	t267 = cos(pkin(19));
	t269 = sin(qJ(2));
	t272 = cos(qJ(2));
	t263 = t266 * t269 - t267 * t272;
	t264 = t266 * t272 + t267 * t269;
	t268 = sin(qJ(3));
	t271 = cos(qJ(3));
	t261 = t263 * t271 + t268 * t264;
	t273 = cos(qJ(1));
	t270 = sin(qJ(1));
	t262 = -t263 * t268 + t264 * t271;
	t1 = [-t273 * t261, -t273 * t262, t270, t273 * pkin(15) + 0; -t270 * t261, t270 * ((-t271 * t266 - t268 * t267) * t272 + t269 * (t268 * t266 - t271 * t267)), -t273, t270 * pkin(15) + 0; t262, -t261, 0, pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 9
	% From fkine_9_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:31:42
	% EndTime: 2020-11-07 14:31:43
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (21->15), mult. (36->16), div. (0->0), fcn. (47->8), ass. (0->12)
	t275 = sin(pkin(19));
	t276 = cos(pkin(19));
	t277 = sin(qJ(3));
	t280 = cos(qJ(3));
	t284 = t280 * t275 + t277 * t276;
	t283 = t277 * t275 - t280 * t276;
	t282 = cos(qJ(1));
	t281 = cos(qJ(2));
	t279 = sin(qJ(1));
	t278 = sin(qJ(2));
	t274 = pkin(15) + (-t284 * t278 - t283 * t281) * pkin(2);
	t1 = [-t282 * t278, -t282 * t281, t279, t274 * t282 + 0; -t279 * t278, -t279 * t281, -t282, t274 * t279 + 0; t281, -t278, 0, pkin(13) + 0 + (-t283 * t278 + t284 * t281) * pkin(2); 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 10
	% From fkine_10_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:31:43
	% EndTime: 2020-11-07 14:31:43
	% DurationCPUTime: 0.12s
	% Computational Cost: add. (27->15), mult. (39->18), div. (0->0), fcn. (50->12), ass. (0->15)
	t289 = sin(pkin(22));
	t291 = cos(pkin(22));
	t294 = sin(pkin(18));
	t296 = cos(pkin(18));
	t298 = t289 * t296 - t291 * t294;
	t297 = t289 * t294 + t291 * t296;
	t295 = cos(qJ(1));
	t293 = sin(qJ(1));
	t292 = cos(pkin(21));
	t290 = sin(pkin(21));
	t288 = qJ(3) + qJ(2);
	t287 = cos(t288);
	t286 = sin(t288);
	t285 = -pkin(1) * sin(qJ(2)) + pkin(15) + (t290 * t298 - t292 * t297) * pkin(4);
	t1 = [t295 * t287, -t295 * t286, t293, t285 * t295 + 0; t293 * t287, -t293 * t286, -t295, t285 * t293 + 0; t286, t287, 0, cos(qJ(2)) * pkin(1) + pkin(13) + 0 + (t290 * t297 + t292 * t298) * pkin(4); 0, 0, 0, 1;];
	Tc_mdh = t1;
end