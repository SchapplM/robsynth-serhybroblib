% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh3m1DE2 (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [4x1]
%   Generalized joint coordinates (joint angles)
% link_index [1x1 uint8]
%   index of the body frame to be returned (0=base).
% pkin [19x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[AB,BC,BE,BG,DA,DC,DT2,EP,GH,GP,HW,OT1,T1A,T1T2,phi1,phi2,phi410,phi78,phi79]';
% 
% Output:
% Tc_mdh [4x4]
%   homogenous transformation matrices for the body frame of "link_index"

% Quelle: HybrDyn-Toolbox
% Datum: 2020-11-07 16:25
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh3m1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(4,1),uint8(0),zeros(19,1)}
assert(isreal(qJ) && all(size(qJ) == [4 1]), ...
  'palh3m1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [4x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh3m1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [19 1]), ...
  'palh3m1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [19x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:02:36
	% EndTime: 2020-11-07 16:02:36
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:02:36
	% EndTime: 2020-11-07 16:02:36
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t265 = cos(qJ(1));
	t264 = sin(qJ(1));
	t1 = [t265, -t264, 0, 0; t264, t265, 0, 0; 0, 0, 1, pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:02:36
	% EndTime: 2020-11-07 16:02:36
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (6->6), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t269 = cos(qJ(1));
	t268 = cos(qJ(2));
	t267 = sin(qJ(1));
	t266 = sin(qJ(2));
	t1 = [t269 * t268, -t269 * t266, t267, t269 * pkin(13) + 0; t267 * t268, -t267 * t266, -t269, t267 * pkin(13) + 0; t266, t268, 0, pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:02:36
	% EndTime: 2020-11-07 16:02:36
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (17->11), mult. (9->8), div. (0->0), fcn. (17->6), ass. (0->7)
	t275 = cos(qJ(1));
	t274 = sin(qJ(1));
	t273 = qJ(2) + qJ(3);
	t272 = cos(t273);
	t271 = sin(t273);
	t270 = cos(qJ(2)) * pkin(1) + pkin(13);
	t1 = [-t275 * t272, t275 * t271, t274, t275 * t270 + 0; -t274 * t272, t274 * t271, -t275, t274 * t270 + 0; -t271, -t272, 0, sin(qJ(2)) * pkin(1) + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:02:36
	% EndTime: 2020-11-07 16:02:37
	% DurationCPUTime: 1.02s
	% Computational Cost: add. (16817->55), mult. (25212->64), div. (1200->4), fcn. (15938->21), ass. (0->45)
	t335 = -pkin(6) - pkin(2);
	t334 = -pkin(6) + pkin(2);
	t333 = -pkin(8) - pkin(10);
	t332 = -pkin(8) + pkin(10);
	t331 = sin(pkin(17)) / 0.2e1;
	t330 = sin(qJ(3)) / 0.2e1;
	t307 = sin(qJ(2));
	t309 = sin(pkin(16));
	t311 = cos(qJ(2));
	t313 = cos(pkin(16));
	t327 = pkin(5) * (t307 * t309 - t311 * t313);
	t322 = (-0.2e1 * t327 + pkin(1)) * pkin(1);
	t292 = sqrt(-((pkin(5) - t335) * (pkin(5) + t335) + t322) * ((pkin(5) - t334) * (pkin(5) + t334) + t322));
	t320 = pkin(5) ^ 2 + t322;
	t293 = pkin(2) ^ 2 - pkin(6) ^ 2 + t320;
	t295 = pkin(1) - t327;
	t326 = pkin(5) * (t307 * t313 + t311 * t309);
	t290 = -t292 * t326 + t295 * t293;
	t291 = t295 * t292 + t293 * t326;
	t310 = cos(qJ(3));
	t324 = 0.1e1 / t320 / pkin(2);
	t288 = (-t290 * t310 / 0.2e1 + t291 * t330) * t324;
	t289 = (t291 * t310 / 0.2e1 + t290 * t330) * t324;
	t302 = pkin(18) + pkin(19);
	t300 = sin(t302);
	t301 = cos(t302);
	t329 = pkin(3) * (t300 * t288 - t301 * t289);
	t328 = pkin(3) * (-t301 * t288 - t300 * t289);
	t323 = (-0.2e1 * t328 + pkin(4)) * pkin(4);
	t321 = pkin(3) ^ 2 + t323;
	t325 = 0.1e1 / t321 / pkin(10);
	t303 = qJ(2) + qJ(3);
	t312 = cos(qJ(1));
	t308 = sin(qJ(1));
	t305 = cos(pkin(17));
	t299 = -pkin(4) * cos(t303) + t311 * pkin(1) + pkin(13);
	t284 = pkin(4) - t328;
	t282 = -pkin(8) ^ 2 + pkin(10) ^ 2 + t321;
	t281 = sqrt(-((pkin(3) - t333) * (pkin(3) + t333) + t323) * ((pkin(3) - t332) * (pkin(3) + t332) + t323));
	t280 = t284 * t281 + t282 * t329;
	t279 = -t281 * t329 + t284 * t282;
	t278 = atan2((t280 * t305 / 0.2e1 + t279 * t331) * t325, (-t279 * t305 / 0.2e1 + t280 * t331) * t325) + t303;
	t277 = cos(t278);
	t276 = sin(t278);
	t1 = [-t312 * t277, t312 * t276, t308, t312 * t299 + 0; -t308 * t277, t308 * t276, -t312, t308 * t299 + 0; -t276, -t277, 0, -pkin(4) * sin(t303) + t307 * pkin(1) + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:02:37
	% EndTime: 2020-11-07 16:02:39
	% DurationCPUTime: 2.12s
	% Computational Cost: add. (42025->61), mult. (63034->76), div. (3000->4), fcn. (39842->23), ass. (0->51)
	t402 = -pkin(6) - pkin(2);
	t401 = -pkin(6) + pkin(2);
	t400 = -pkin(8) - pkin(10);
	t399 = -pkin(8) + pkin(10);
	t398 = sin(pkin(17)) / 0.2e1;
	t397 = sin(qJ(3)) / 0.2e1;
	t368 = sin(qJ(2));
	t370 = sin(pkin(16));
	t373 = cos(qJ(2));
	t375 = cos(pkin(16));
	t394 = pkin(5) * (t368 * t370 - t373 * t375);
	t385 = (-0.2e1 * t394 + pkin(1)) * pkin(1);
	t352 = sqrt(-((pkin(5) - t402) * (pkin(5) + t402) + t385) * ((pkin(5) - t401) * (pkin(5) + t401) + t385));
	t383 = pkin(5) ^ 2 + t385;
	t353 = pkin(2) ^ 2 - pkin(6) ^ 2 + t383;
	t355 = pkin(1) - t394;
	t393 = pkin(5) * (t368 * t375 + t373 * t370);
	t350 = -t352 * t393 + t355 * t353;
	t351 = t355 * t352 + t353 * t393;
	t372 = cos(qJ(3));
	t391 = 0.1e1 / t383 / pkin(2);
	t348 = (-t350 * t372 / 0.2e1 + t351 * t397) * t391;
	t349 = (t351 * t372 / 0.2e1 + t350 * t397) * t391;
	t362 = pkin(18) + pkin(19);
	t360 = sin(t362);
	t361 = cos(t362);
	t396 = pkin(3) * (t360 * t348 - t361 * t349);
	t395 = pkin(3) * (-t361 * t348 - t360 * t349);
	t386 = (-0.2e1 * t395 + pkin(4)) * pkin(4);
	t384 = pkin(3) ^ 2 + t386;
	t392 = 0.1e1 / t384 / pkin(10);
	t366 = sin(qJ(4));
	t369 = sin(qJ(1));
	t390 = t369 * t366;
	t371 = cos(qJ(4));
	t389 = t369 * t371;
	t374 = cos(qJ(1));
	t388 = t374 * t366;
	t387 = t374 * t371;
	t363 = qJ(2) + qJ(3);
	t341 = sqrt(-((pkin(3) - t400) * (pkin(3) + t400) + t386) * ((pkin(3) - t399) * (pkin(3) + t399) + t386));
	t342 = -pkin(8) ^ 2 + pkin(10) ^ 2 + t384;
	t344 = pkin(4) - t395;
	t339 = -t341 * t396 + t344 * t342;
	t340 = t344 * t341 + t342 * t396;
	t365 = cos(pkin(17));
	t338 = atan2((t340 * t365 / 0.2e1 + t339 * t398) * t392, (-t339 * t365 / 0.2e1 + t340 * t398) * t392) + t363;
	t336 = sin(t338);
	t337 = cos(t338);
	t382 = -pkin(9) * t337 - pkin(11) * t336 - pkin(4) * cos(t363) + t373 * pkin(1) + pkin(13);
	t1 = [-t337 * t387 + t390, t337 * t388 + t389, -t374 * t336, t382 * t374 + 0; -t337 * t389 - t388, t337 * t390 - t387, -t369 * t336, t382 * t369 + 0; -t336 * t371, t336 * t366, t337, -t336 * pkin(9) + t337 * pkin(11) - pkin(4) * sin(t363) + t368 * pkin(1) + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:02:39
	% EndTime: 2020-11-07 16:02:39
	% DurationCPUTime: 0.08s
	% Computational Cost: add. (667->27), mult. (1014->34), div. (48->2), fcn. (668->13), ass. (0->24)
	t433 = -pkin(6) - pkin(2);
	t432 = -pkin(6) + pkin(2);
	t431 = cos(pkin(15)) / 0.2e1;
	t415 = sin(qJ(2));
	t417 = sin(pkin(16));
	t419 = cos(qJ(2));
	t421 = cos(pkin(16));
	t430 = pkin(1) * (t415 * t417 - t419 * t421);
	t429 = pkin(1) * (t415 * t421 + t419 * t417);
	t427 = pkin(1) ^ 2 - 0.2e1 * pkin(5) * t430;
	t426 = pkin(5) ^ 2 + t427;
	t428 = 0.1e1 / t426 / pkin(6);
	t420 = cos(qJ(1));
	t418 = sin(pkin(15));
	t416 = sin(qJ(1));
	t411 = -pkin(5) + t430;
	t409 = -pkin(2) ^ 2 + pkin(6) ^ 2 + t426;
	t408 = sqrt(-((pkin(5) - t433) * (pkin(5) + t433) + t427) * ((pkin(5) - t432) * (pkin(5) + t432) + t427));
	t407 = -t411 * t408 + t409 * t429;
	t406 = -t408 * t429 - t411 * t409;
	t405 = atan2((t407 * t431 - t406 * t418 / 0.2e1) * t428, (t406 * t431 + t407 * t418 / 0.2e1) * t428);
	t404 = cos(t405);
	t403 = sin(t405);
	t1 = [t420 * t404, -t420 * t403, t416, -t420 * pkin(7) + 0; t416 * t404, -t416 * t403, -t420, -t416 * pkin(7) + 0; t403, t404, 0, pkin(14) + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 7
	% From fkine_7_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:02:39
	% EndTime: 2020-11-07 16:02:39
	% DurationCPUTime: 0.09s
	% Computational Cost: add. (675->29), mult. (1017->35), div. (48->2), fcn. (671->13), ass. (0->25)
	t465 = -pkin(6) - pkin(2);
	t464 = -pkin(6) + pkin(2);
	t463 = sin(pkin(19)) / 0.2e1;
	t449 = sin(qJ(2));
	t451 = sin(pkin(16));
	t452 = cos(qJ(2));
	t454 = cos(pkin(16));
	t462 = pkin(5) * (t449 * t451 - t452 * t454);
	t461 = pkin(5) * (t449 * t454 + t452 * t451);
	t459 = (-0.2e1 * t462 + pkin(1)) * pkin(1);
	t458 = pkin(5) ^ 2 + t459;
	t460 = 0.1e1 / t458 / pkin(2);
	t453 = cos(qJ(1));
	t450 = sin(qJ(1));
	t448 = cos(pkin(19));
	t446 = t452 * pkin(1) + pkin(13);
	t442 = pkin(1) - t462;
	t440 = pkin(2) ^ 2 - pkin(6) ^ 2 + t458;
	t439 = sqrt(-((pkin(5) - t465) * (pkin(5) + t465) + t459) * ((pkin(5) - t464) * (pkin(5) + t464) + t459));
	t438 = t442 * t439 + t440 * t461;
	t437 = -t439 * t461 + t442 * t440;
	t436 = qJ(2) + atan2((t438 * t448 / 0.2e1 + t437 * t463) * t460, (-t437 * t448 / 0.2e1 + t438 * t463) * t460);
	t435 = cos(t436);
	t434 = sin(t436);
	t1 = [t453 * t435, -t453 * t434, t450, t453 * t446 + 0; t450 * t435, -t450 * t434, -t453, t450 * t446 + 0; t434, t435, 0, t449 * pkin(1) + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 8
	% From fkine_8_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 16:02:39
	% EndTime: 2020-11-07 16:02:40
	% DurationCPUTime: 0.60s
	% Computational Cost: add. (9417->57), mult. (14112->66), div. (672->3), fcn. (8951->22), ass. (0->45)
	t526 = -pkin(6) - pkin(2);
	t525 = -pkin(6) + pkin(2);
	t524 = -pkin(8) - pkin(10);
	t523 = -pkin(8) + pkin(10);
	t496 = sin(qJ(2));
	t498 = sin(pkin(16));
	t500 = cos(qJ(2));
	t502 = cos(pkin(16));
	t516 = pkin(5) * (t496 * t498 - t500 * t502);
	t512 = (-0.2e1 * t516 + pkin(1)) * pkin(1);
	t483 = sqrt(-((pkin(5) - t526) * (pkin(5) + t526) + t512) * ((pkin(5) - t525) * (pkin(5) + t525) + t512));
	t510 = pkin(5) ^ 2 + t512;
	t484 = pkin(2) ^ 2 - pkin(6) ^ 2 + t510;
	t486 = pkin(1) - t516;
	t515 = pkin(5) * (t496 * t502 + t500 * t498);
	t481 = -t483 * t515 + t486 * t484;
	t522 = -t481 / 0.2e1;
	t482 = t486 * t483 + t484 * t515;
	t521 = t482 / 0.2e1;
	t520 = sin(pkin(19)) / 0.2e1;
	t519 = sin(qJ(3)) / 0.2e1;
	t499 = cos(qJ(3));
	t514 = 0.1e1 / t510 / pkin(2);
	t479 = (t482 * t519 + t499 * t522) * t514;
	t480 = (t481 * t519 + t499 * t521) * t514;
	t492 = pkin(18) + pkin(19);
	t490 = sin(t492);
	t491 = cos(t492);
	t518 = pkin(4) * (t490 * t479 - t491 * t480);
	t517 = pkin(4) * (-t491 * t479 - t490 * t480);
	t513 = -0.2e1 * pkin(3) * t517 + pkin(4) ^ 2;
	t511 = pkin(3) ^ 2 + t513;
	t509 = 0.1e1 / t511 / pkin(8) / 0.2e1;
	t494 = cos(pkin(19));
	t477 = pkin(18) - atan2((t481 * t520 + t494 * t521) * t514, (t482 * t520 + t494 * t522) * t514) - qJ(2);
	t501 = cos(qJ(1));
	t497 = sin(qJ(1));
	t474 = pkin(3) * cos(t477) + t500 * pkin(1) + pkin(13);
	t472 = -pkin(3) + t517;
	t470 = pkin(8) ^ 2 - pkin(10) ^ 2 + t511;
	t469 = sqrt(-((pkin(3) - t524) * (pkin(3) + t524) + t513) * ((pkin(3) - t523) * (pkin(3) + t523) + t513));
	t468 = -atan2((-t472 * t469 + t470 * t518) * t509, (-t469 * t518 - t472 * t470) * t509) + t477;
	t467 = cos(t468);
	t466 = sin(t468);
	t1 = [-t501 * t467, -t501 * t466, t497, t501 * t474 + 0; -t497 * t467, -t497 * t466, -t501, t497 * t474 + 0; t466, -t467, 0, -pkin(3) * sin(t477) + t496 * pkin(1) + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end