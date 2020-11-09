% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh1m2DE2 (for one body)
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
% Datum: 2020-11-07 14:34
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh1m2DE2_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(4,1),uint8(0),zeros(22,1)}
assert(isreal(qJ) && all(size(qJ) == [4 1]), ...
  'palh1m2DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [4x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh1m2DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [22 1]), ...
  'palh1m2DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [22x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:33:30
	% EndTime: 2020-11-07 14:33:30
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:33:30
	% EndTime: 2020-11-07 14:33:30
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t202 = cos(qJ(1));
	t201 = sin(qJ(1));
	t1 = [t202, -t201, 0, 0; t201, t202, 0, 0; 0, 0, 1, pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:33:30
	% EndTime: 2020-11-07 14:33:30
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (9->9), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t206 = cos(qJ(1));
	t205 = cos(qJ(2));
	t204 = sin(qJ(1));
	t203 = sin(qJ(2));
	t1 = [-t206 * t203, -t206 * t205, t204, t206 * pkin(15) + 0; -t204 * t203, -t204 * t205, -t206, t204 * pkin(15) + 0; t205, -t203, 0, pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:33:30
	% EndTime: 2020-11-07 14:33:30
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (15->9), mult. (9->8), div. (0->0), fcn. (17->6), ass. (0->7)
	t212 = cos(qJ(1));
	t211 = sin(qJ(1));
	t210 = qJ(2) + qJ(3);
	t209 = cos(t210);
	t208 = sin(t210);
	t207 = -sin(qJ(2)) * pkin(1) + pkin(15);
	t1 = [t212 * t209, -t212 * t208, t211, t212 * t207 + 0; t211 * t209, -t211 * t208, -t212, t211 * t207 + 0; t208, t209, 0, cos(qJ(2)) * pkin(1) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:33:30
	% EndTime: 2020-11-07 14:33:31
	% DurationCPUTime: 0.06s
	% Computational Cost: add. (231->21), mult. (372->26), div. (0->0), fcn. (578->17), ass. (0->25)
	t224 = qJ(2) + qJ(3);
	t225 = sin(pkin(20));
	t226 = cos(pkin(20));
	t230 = sin(pkin(18));
	t234 = cos(pkin(18));
	t218 = -t234 * t225 + t230 * t226;
	t219 = t230 * t225 + t234 * t226;
	t227 = sin(qJ(3));
	t231 = cos(qJ(3));
	t216 = t218 * t231 - t227 * t219;
	t217 = t227 * t218 + t219 * t231;
	t228 = sin(qJ(2));
	t232 = cos(qJ(2));
	t236 = t216 * t232 - t217 * t228;
	t235 = t216 * t228 + t217 * t232;
	t233 = cos(qJ(1));
	t229 = sin(qJ(1));
	t223 = pkin(22) + pkin(21);
	t222 = cos(t223);
	t221 = sin(t223);
	t220 = pkin(5) * cos(t224) - t228 * pkin(1) + pkin(15);
	t215 = atan2(t235 * t221 - t236 * t222, -t236 * t221 - t235 * t222) + t224;
	t214 = cos(t215);
	t213 = sin(t215);
	t1 = [t233 * t214, -t233 * t213, t229, t233 * t220 + 0; t229 * t214, -t229 * t213, -t233, t229 * t220 + 0; t213, t214, 0, pkin(5) * sin(t224) + t232 * pkin(1) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:33:31
	% EndTime: 2020-11-07 14:33:31
	% DurationCPUTime: 0.17s
	% Computational Cost: add. (404->47), mult. (594->56), div. (0->0), fcn. (888->32), ass. (0->41)
	t255 = pkin(22) + pkin(21);
	t250 = pkin(18) - pkin(20) - t255;
	t248 = qJ(1) + t250;
	t278 = -sin(t248) / 0.2e1;
	t249 = -qJ(1) + t250;
	t277 = -cos(t249) / 0.2e1;
	t260 = sin(qJ(4));
	t263 = sin(qJ(1));
	t276 = t263 * t260;
	t265 = cos(qJ(4));
	t275 = t263 * t265;
	t268 = cos(qJ(1));
	t274 = t268 * t260;
	t273 = t268 * t265;
	t272 = qJ(2) + qJ(3);
	t258 = sin(pkin(20));
	t259 = cos(pkin(20));
	t264 = sin(pkin(18));
	t269 = cos(pkin(18));
	t242 = -t269 * t258 + t264 * t259;
	t243 = t264 * t258 + t269 * t259;
	t261 = sin(qJ(3));
	t266 = cos(qJ(3));
	t240 = t242 * t266 - t261 * t243;
	t241 = t261 * t242 + t243 * t266;
	t262 = sin(qJ(2));
	t267 = cos(qJ(2));
	t271 = t240 * t267 - t241 * t262;
	t270 = t240 * t262 + t241 * t267;
	t257 = qJ(1) - qJ(2);
	t256 = qJ(1) + qJ(2);
	t254 = qJ(1) - t272;
	t253 = qJ(1) + t272;
	t252 = cos(t255);
	t251 = sin(t255);
	t246 = cos(t248);
	t245 = sin(t249);
	t239 = atan2(t270 * t251 - t271 * t252, -t271 * t251 - t270 * t252) + t272;
	t238 = cos(t239);
	t237 = sin(t239);
	t1 = [t238 * t273 + t276, -t238 * t274 + t275, t268 * t237, t268 * pkin(15) + 0 + (-t245 / 0.2e1 + t278) * pkin(11) + (-t246 / 0.2e1 + t277) * pkin(9) + (cos(t254) / 0.2e1 + cos(t253) / 0.2e1) * pkin(5) + (-sin(t256) / 0.2e1 + sin(t257) / 0.2e1) * pkin(1); t238 * t275 - t274, -t238 * t276 - t273, t263 * t237, t263 * pkin(15) + 0 + (t246 / 0.2e1 + t277) * pkin(11) + (t245 / 0.2e1 + t278) * pkin(9) + (sin(t253) / 0.2e1 + sin(t254) / 0.2e1) * pkin(5) + (-cos(t257) / 0.2e1 + cos(t256) / 0.2e1) * pkin(1); t237 * t265, -t237 * t260, -t238, pkin(11) * cos(t250) - pkin(9) * sin(t250) + pkin(5) * sin(t272) + t267 * pkin(1) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:33:31
	% EndTime: 2020-11-07 14:33:31
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (25->11), mult. (42->14), div. (0->0), fcn. (68->8), ass. (0->13)
	t286 = sin(pkin(18));
	t287 = sin(pkin(17));
	t290 = cos(pkin(18));
	t291 = cos(pkin(17));
	t282 = t286 * t291 - t290 * t287;
	t283 = t287 * t286 + t291 * t290;
	t284 = sin(qJ(2));
	t288 = cos(qJ(2));
	t279 = t282 * t288 - t284 * t283;
	t289 = cos(qJ(1));
	t285 = sin(qJ(1));
	t280 = t284 * t282 + t283 * t288;
	t1 = [t279 * t289, -t280 * t289, t285, -t289 * pkin(14) + 0; t279 * t285, -t280 * t285, -t289, -t285 * pkin(14) + 0; t280, t279, 0, -pkin(16) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 7
	% From fkine_7_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:33:31
	% EndTime: 2020-11-07 14:33:31
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (31->15), mult. (13->10), div. (0->0), fcn. (17->10), ass. (0->11)
	t299 = pkin(18) - pkin(22);
	t301 = cos(qJ(1));
	t300 = sin(qJ(1));
	t298 = -qJ(1) + t299;
	t297 = qJ(1) + t299;
	t296 = -sin(qJ(2)) * pkin(1) + pkin(15);
	t295 = cos(t298);
	t294 = sin(t297);
	t293 = -cos(t297) / 0.2e1;
	t292 = sin(t298) / 0.2e1;
	t1 = [-t295 / 0.2e1 + t293, t294 / 0.2e1 + t292, t300, t301 * t296 + 0; -t294 / 0.2e1 + t292, t295 / 0.2e1 + t293, -t301, t300 * t296 + 0; -sin(t299), -cos(t299), 0, cos(qJ(2)) * pkin(1) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 8
	% From fkine_8_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:33:31
	% EndTime: 2020-11-07 14:33:31
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (27->12), mult. (30->10), div. (0->0), fcn. (68->9), ass. (0->10)
	t310 = cos(qJ(1));
	t309 = cos(qJ(3));
	t308 = sin(qJ(1));
	t307 = sin(qJ(3));
	t306 = cos(pkin(19));
	t305 = sin(pkin(19));
	t304 = qJ(2) + atan2(t307 * t305 - t309 * t306, t309 * t305 + t307 * t306);
	t303 = cos(t304);
	t302 = sin(t304);
	t1 = [-t310 * t302, -t310 * t303, t308, t310 * pkin(15) + 0; -t308 * t302, -t308 * t303, -t310, t308 * pkin(15) + 0; t303, -t302, 0, pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 9
	% From fkine_9_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:33:31
	% EndTime: 2020-11-07 14:33:31
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (53->12), mult. (69->12), div. (0->0), fcn. (152->12), ass. (0->14)
	t319 = sin(pkin(19));
	t320 = cos(pkin(19));
	t321 = sin(qJ(3));
	t323 = cos(qJ(3));
	t317 = t323 * t319 + t321 * t320;
	t318 = t321 * t319 - t323 * t320;
	t315 = qJ(2) + atan2(t318, t317);
	t324 = cos(qJ(1));
	t322 = sin(qJ(1));
	t314 = -pkin(2) * sin(t315) + pkin(15);
	t313 = atan2(t318, -t317) + t315;
	t312 = cos(t313);
	t311 = sin(t313);
	t1 = [t324 * t311, t324 * t312, t322, t324 * t314 + 0; t322 * t311, t322 * t312, -t324, t322 * t314 + 0; -t312, t311, 0, pkin(2) * cos(t315) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 10
	% From fkine_10_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:33:31
	% EndTime: 2020-11-07 14:33:31
	% DurationCPUTime: 0.06s
	% Computational Cost: add. (200->26), mult. (290->30), div. (0->0), fcn. (481->18), ass. (0->25)
	t341 = sin(pkin(22));
	t342 = cos(pkin(22));
	t346 = sin(pkin(18));
	t350 = cos(pkin(18));
	t333 = t346 * t341 + t342 * t350;
	t334 = t350 * t341 - t346 * t342;
	t344 = sin(qJ(2));
	t348 = cos(qJ(2));
	t329 = -qJ(2) + pkin(21) - atan2(t333 * t348 - t334 * t344, t344 * t333 + t334 * t348);
	t351 = pkin(4) * sin(t329) - t344 * pkin(1) + pkin(15);
	t349 = cos(qJ(1));
	t347 = cos(qJ(3));
	t345 = sin(qJ(1));
	t343 = sin(qJ(3));
	t340 = pkin(22) + pkin(21);
	t339 = cos(t340);
	t338 = sin(t340);
	t336 = t343 * t346 + t350 * t347;
	t335 = -t350 * t343 + t347 * t346;
	t332 = t344 * t335 + t336 * t348;
	t331 = -t335 * t348 + t344 * t336;
	t327 = -atan2(t331 * t339 + t338 * t332, -t338 * t331 + t332 * t339) + t329;
	t326 = cos(t327);
	t325 = sin(t327);
	t1 = [-t349 * t325, t349 * t326, t345, t351 * t349 + 0; -t345 * t325, t345 * t326, -t349, t351 * t345 + 0; -t326, -t325, 0, pkin(4) * cos(t329) + t348 * pkin(1) + pkin(13) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end