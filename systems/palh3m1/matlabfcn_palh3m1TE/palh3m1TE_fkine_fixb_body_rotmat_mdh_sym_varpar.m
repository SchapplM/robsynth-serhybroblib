% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh3m1TE (for one body)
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
% Datum: 2020-11-07 15:03
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh3m1TE_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(4,1),uint8(0),zeros(19,1)}
assert(isreal(qJ) && all(size(qJ) == [4 1]), ...
  'palh3m1TE_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [4x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh3m1TE_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [19 1]), ...
  'palh3m1TE_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [19x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:46:14
	% EndTime: 2020-11-07 14:46:14
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:46:14
	% EndTime: 2020-11-07 14:46:14
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t277 = cos(qJ(1));
	t276 = sin(qJ(1));
	t1 = [t277, -t276, 0, 0; t276, t277, 0, 0; 0, 0, 1, pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:46:14
	% EndTime: 2020-11-07 14:46:14
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (6->6), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t281 = cos(qJ(1));
	t280 = cos(qJ(2));
	t279 = sin(qJ(1));
	t278 = sin(qJ(2));
	t1 = [t281 * t280, -t281 * t278, t279, t281 * pkin(13) + 0; t279 * t280, -t279 * t278, -t281, t279 * pkin(13) + 0; t278, t280, 0, pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:46:14
	% EndTime: 2020-11-07 14:46:14
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (13->9), mult. (27->12), div. (0->0), fcn. (41->6), ass. (0->10)
	t286 = cos(qJ(2));
	t290 = pkin(1) * t286 + pkin(13);
	t282 = sin(qJ(3));
	t283 = sin(qJ(2));
	t285 = cos(qJ(3));
	t289 = t286 * t282 + t283 * t285;
	t288 = t283 * t282 - t286 * t285;
	t287 = cos(qJ(1));
	t284 = sin(qJ(1));
	t1 = [t288 * t287, t289 * t287, t284, t290 * t287 + 0; t288 * t284, t289 * t284, -t287, t290 * t284 + 0; -t289, t288, 0, t283 * pkin(1) + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:46:14
	% EndTime: 2020-11-07 14:46:16
	% DurationCPUTime: 1.30s
	% Computational Cost: add. (16819->58), mult. (25272->81), div. (1200->4), fcn. (16001->16), ass. (0->49)
	t343 = -pkin(6) - pkin(2);
	t342 = -pkin(6) + pkin(2);
	t341 = -pkin(8) - pkin(10);
	t340 = -pkin(8) + pkin(10);
	t339 = cos(pkin(16));
	t338 = sin(pkin(16));
	t337 = cos(pkin(17));
	t336 = sin(pkin(17));
	t335 = pkin(18) + pkin(19);
	t305 = cos(qJ(2));
	t334 = pkin(1) * t305 + pkin(13);
	t333 = cos(t335);
	t332 = sin(t335);
	t301 = sin(qJ(3));
	t302 = sin(qJ(2));
	t304 = cos(qJ(3));
	t331 = t301 * t305 + t302 * t304;
	t299 = t301 * t302 - t304 * t305;
	t330 = pkin(5) * (t302 * t339 + t305 * t338);
	t329 = pkin(5) * (t302 * t338 - t305 * t339);
	t328 = -t329 + pkin(1);
	t327 = (-0.2e1 * t329 + pkin(1)) * pkin(1);
	t326 = pkin(5) ^ 2 + t327;
	t325 = 0.1e1 / pkin(2) / t326;
	t324 = pkin(2) ^ 2 - pkin(6) ^ 2 + t326;
	t323 = sqrt(-((pkin(5) - t343) * (pkin(5) + t343) + t327) * ((pkin(5) - t342) * (pkin(5) + t342) + t327));
	t322 = (-t323 * t330 + t324 * t328) * t325;
	t321 = (t323 * t328 + t324 * t330) * t325 / 0.2e1;
	t320 = t304 * t321 + t301 * t322 / 0.2e1;
	t319 = -t304 * t322 / 0.2e1 + t301 * t321;
	t318 = pkin(3) * (-t319 * t333 - t320 * t332);
	t317 = pkin(3) * (t319 * t332 - t320 * t333);
	t316 = -t318 + pkin(4);
	t315 = (-0.2e1 * t318 + pkin(4)) * pkin(4);
	t314 = pkin(3) ^ 2 + t315;
	t313 = 0.1e1 / pkin(10) / t314;
	t312 = -pkin(8) ^ 2 + pkin(10) ^ 2 + t314;
	t311 = sqrt(-((pkin(3) - t341) * (pkin(3) + t341) + t315) * ((pkin(3) - t340) * (pkin(3) + t340) + t315));
	t310 = (-t311 * t317 + t312 * t316) * t313;
	t309 = (t311 * t316 + t312 * t317) * t313 / 0.2e1;
	t306 = cos(qJ(1));
	t303 = sin(qJ(1));
	t298 = t299 * t306;
	t297 = t331 * t306;
	t296 = t299 * t303;
	t295 = t331 * t303;
	t292 = t337 * t309 + t336 * t310 / 0.2e1;
	t291 = -t337 * t310 / 0.2e1 + t336 * t309;
	t1 = [t291 * t298 + t292 * t297, t291 * t297 - t292 * t298, t303, t298 * pkin(4) + t306 * t334 + 0; t291 * t296 + t292 * t295, t291 * t295 - t292 * t296, -t306, pkin(4) * t296 + t303 * t334 + 0; -t291 * t331 + t292 * t299, t291 * t299 + t292 * t331, 0, pkin(1) * t302 - pkin(4) * t331 + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:46:16
	% EndTime: 2020-11-07 14:46:18
	% DurationCPUTime: 2.66s
	% Computational Cost: add. (42038->71), mult. (63166->97), div. (3000->4), fcn. (39977->18), ass. (0->57)
	t404 = -pkin(6) - pkin(2);
	t403 = -pkin(6) + pkin(2);
	t402 = -pkin(8) - pkin(10);
	t401 = -pkin(8) + pkin(10);
	t400 = cos(pkin(16));
	t399 = sin(pkin(16));
	t398 = cos(pkin(17));
	t397 = sin(pkin(17));
	t396 = pkin(18) + pkin(19);
	t366 = cos(qJ(2));
	t395 = pkin(1) * t366 + pkin(13);
	t394 = cos(t396);
	t393 = sin(t396);
	t361 = sin(qJ(3));
	t362 = sin(qJ(2));
	t365 = cos(qJ(3));
	t392 = t361 * t366 + t362 * t365;
	t358 = t361 * t362 - t365 * t366;
	t391 = pkin(5) * (t362 * t400 + t366 * t399);
	t390 = pkin(5) * (t362 * t399 - t366 * t400);
	t389 = -t390 + pkin(1);
	t388 = (-0.2e1 * t390 + pkin(1)) * pkin(1);
	t387 = pkin(5) ^ 2 + t388;
	t386 = 0.1e1 / pkin(2) / t387;
	t385 = pkin(2) ^ 2 - pkin(6) ^ 2 + t387;
	t384 = sqrt(-((pkin(5) - t404) * (pkin(5) + t404) + t388) * ((pkin(5) - t403) * (pkin(5) + t403) + t388));
	t383 = (-t384 * t391 + t389 * t385) * t386;
	t382 = (t389 * t384 + t385 * t391) * t386 / 0.2e1;
	t381 = t365 * t382 + t361 * t383 / 0.2e1;
	t380 = -t365 * t383 / 0.2e1 + t361 * t382;
	t379 = pkin(3) * (-t394 * t380 - t393 * t381);
	t378 = pkin(3) * (t393 * t380 - t394 * t381);
	t377 = -t379 + pkin(4);
	t376 = (-0.2e1 * t379 + pkin(4)) * pkin(4);
	t375 = pkin(3) ^ 2 + t376;
	t374 = 0.1e1 / pkin(10) / t375;
	t373 = -pkin(8) ^ 2 + pkin(10) ^ 2 + t375;
	t372 = sqrt(-((pkin(3) - t402) * (pkin(3) + t402) + t376) * ((pkin(3) - t401) * (pkin(3) + t401) + t376));
	t371 = (-t372 * t378 + t377 * t373) * t374;
	t370 = (t377 * t372 + t373 * t378) * t374 / 0.2e1;
	t367 = cos(qJ(1));
	t364 = cos(qJ(4));
	t363 = sin(qJ(1));
	t360 = sin(qJ(4));
	t357 = t358 * t367;
	t356 = t392 * t367;
	t355 = t358 * t363;
	t354 = t392 * t363;
	t351 = t398 * t370 + t397 * t371 / 0.2e1;
	t350 = -t398 * t371 / 0.2e1 + t397 * t370;
	t349 = t350 * t358 + t351 * t392;
	t348 = -t350 * t392 + t351 * t358;
	t347 = t350 * t356 - t351 * t357;
	t346 = t350 * t357 + t351 * t356;
	t345 = t350 * t354 - t351 * t355;
	t344 = t350 * t355 + t351 * t354;
	t1 = [t346 * t364 + t360 * t363, -t346 * t360 + t363 * t364, -t347, t357 * pkin(4) + t346 * pkin(9) - t347 * pkin(11) + t395 * t367 + 0; t344 * t364 - t360 * t367, -t344 * t360 - t364 * t367, -t345, pkin(4) * t355 + pkin(9) * t344 - pkin(11) * t345 + t395 * t363 + 0; t348 * t364, -t348 * t360, -t349, pkin(1) * t362 - pkin(4) * t392 + pkin(9) * t348 - t349 * pkin(11) + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:46:18
	% EndTime: 2020-11-07 14:46:19
	% DurationCPUTime: 0.11s
	% Computational Cost: add. (335->27), mult. (510->34), div. (24->2), fcn. (332->10), ass. (0->23)
	t435 = -pkin(6) - pkin(2);
	t434 = -pkin(6) + pkin(2);
	t433 = sin(pkin(15));
	t416 = sin(qJ(2));
	t418 = sin(pkin(16));
	t419 = cos(qJ(2));
	t421 = cos(pkin(16));
	t432 = pkin(1) * (t416 * t418 - t419 * t421);
	t431 = pkin(1) * (t416 * t421 + t419 * t418);
	t429 = pkin(1) ^ 2 - 0.2e1 * pkin(5) * t432;
	t427 = pkin(5) ^ 2 + t429;
	t430 = 0.1e1 / t427 / pkin(6);
	t428 = cos(pkin(15)) / 0.2e1;
	t409 = sqrt(-((pkin(5) - t435) * (pkin(5) + t435) + t429) * ((pkin(5) - t434) * (pkin(5) + t434) + t429));
	t410 = -pkin(2) ^ 2 + pkin(6) ^ 2 + t427;
	t412 = -pkin(5) + t432;
	t426 = -t412 * t409 + t410 * t431;
	t425 = -t409 * t431 - t412 * t410;
	t420 = cos(qJ(1));
	t417 = sin(qJ(1));
	t406 = (t426 * t428 - t425 * t433 / 0.2e1) * t430;
	t405 = (t425 * t428 + t426 * t433 / 0.2e1) * t430;
	t1 = [t420 * t405, -t420 * t406, t417, -t420 * pkin(7) + 0; t417 * t405, -t417 * t406, -t420, -t417 * pkin(7) + 0; t406, t405, 0, pkin(14) + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 7
	% From fkine_7_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:46:19
	% EndTime: 2020-11-07 14:46:19
	% DurationCPUTime: 0.10s
	% Computational Cost: add. (673->30), mult. (1035->39), div. (48->2), fcn. (677->10), ass. (0->26)
	t463 = -pkin(6) - pkin(2);
	t462 = -pkin(6) + pkin(2);
	t461 = cos(pkin(16));
	t460 = sin(pkin(16));
	t459 = cos(pkin(19));
	t458 = sin(pkin(19));
	t442 = cos(qJ(2));
	t457 = pkin(1) * t442 + pkin(13);
	t440 = sin(qJ(2));
	t453 = pkin(5) * (t440 * t460 - t442 * t461);
	t451 = (-0.2e1 * t453 + pkin(1)) * pkin(1);
	t447 = sqrt(-((pkin(5) - t463) * (pkin(5) + t463) + t451) * ((pkin(5) - t462) * (pkin(5) + t462) + t451));
	t450 = pkin(5) ^ 2 + t451;
	t448 = pkin(2) ^ 2 - pkin(6) ^ 2 + t450;
	t449 = 0.1e1 / pkin(2) / t450;
	t452 = -t453 + pkin(1);
	t454 = pkin(5) * (t440 * t461 + t442 * t460);
	t445 = (t452 * t447 + t448 * t454) * t449 / 0.2e1;
	t446 = (-t447 * t454 + t452 * t448) * t449;
	t436 = -t459 * t446 / 0.2e1 + t458 * t445;
	t437 = t459 * t445 + t458 * t446 / 0.2e1;
	t456 = t442 * t436 - t440 * t437;
	t455 = t440 * t436 + t442 * t437;
	t443 = cos(qJ(1));
	t441 = sin(qJ(1));
	t1 = [t456 * t443, -t455 * t443, t441, t457 * t443 + 0; t456 * t441, -t455 * t441, -t443, t457 * t441 + 0; t455, t456, 0, t440 * pkin(1) + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 8
	% From fkine_8_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:46:19
	% EndTime: 2020-11-07 14:46:20
	% DurationCPUTime: 1.40s
	% Computational Cost: add. (18805->63), mult. (28315->92), div. (1344->4), fcn. (17931->18), ass. (0->55)
	t523 = -pkin(6) - pkin(2);
	t522 = -pkin(6) + pkin(2);
	t521 = -pkin(8) - pkin(10);
	t520 = -pkin(8) + pkin(10);
	t519 = cos(pkin(16));
	t518 = cos(qJ(3));
	t517 = sin(pkin(16));
	t516 = sin(qJ(3));
	t515 = cos(pkin(19));
	t514 = sin(pkin(19));
	t513 = pkin(18) + pkin(19);
	t482 = cos(qJ(2));
	t512 = pkin(1) * t482 + pkin(13);
	t511 = cos(t513);
	t510 = sin(t513);
	t480 = sin(qJ(2));
	t508 = pkin(5) * (t480 * t517 - t482 * t519);
	t506 = (-0.2e1 * t508 + pkin(1)) * pkin(1);
	t502 = sqrt(-((pkin(5) - t523) * (pkin(5) + t523) + t506) * ((pkin(5) - t522) * (pkin(5) + t522) + t506));
	t505 = pkin(5) ^ 2 + t506;
	t503 = pkin(2) ^ 2 - pkin(6) ^ 2 + t505;
	t504 = 0.1e1 / pkin(2) / t505;
	t507 = -t508 + pkin(1);
	t509 = pkin(5) * (t480 * t519 + t482 * t517);
	t501 = (-t502 * t509 + t507 * t503) * t504;
	t499 = -t501 / 0.2e1;
	t500 = (t507 * t502 + t503 * t509) * t504 / 0.2e1;
	t474 = t515 * t499 + t514 * t500;
	t498 = t501 / 0.2e1;
	t475 = t514 * t498 + t515 * t500;
	t473 = t482 * t474 - t480 * t475;
	t472 = t480 * t474 + t482 * t475;
	t497 = t516 * t498 + t518 * t500;
	t496 = t518 * t499 + t516 * t500;
	t495 = pkin(4) * (-t511 * t496 - t510 * t497);
	t494 = pkin(4) * (t510 * t496 - t511 * t497);
	t493 = t495 - pkin(3);
	t492 = -0.2e1 * pkin(3) * t495 + pkin(4) ^ 2;
	t491 = pkin(3) ^ 2 + t492;
	t490 = 0.1e1 / pkin(8) / t491;
	t489 = pkin(8) ^ 2 - pkin(10) ^ 2 + t491;
	t488 = sqrt(-((pkin(3) - t521) * (pkin(3) + t521) + t492) * ((pkin(3) - t520) * (pkin(3) + t520) + t492));
	t487 = (-t488 * t494 - t493 * t489) * t490;
	t486 = -(-t493 * t488 + t489 * t494) * t490 / 0.2e1;
	t483 = cos(qJ(1));
	t481 = sin(qJ(1));
	t479 = cos(pkin(18));
	t478 = sin(pkin(18));
	t471 = t472 * t483;
	t470 = t473 * t483;
	t469 = t472 * t481;
	t468 = t473 * t481;
	t465 = -t479 * t487 / 0.2e1 + t478 * t486;
	t464 = t478 * t487 / 0.2e1 + t479 * t486;
	t1 = [-t471 * t464 + t470 * t465, -t470 * t464 - t471 * t465, t481, 0 + t512 * t483 + (t470 * t479 + t471 * t478) * pkin(3); -t469 * t464 + t468 * t465, -t468 * t464 - t469 * t465, -t483, 0 + t512 * t481 + (t468 * t479 + t469 * t478) * pkin(3); t473 * t464 + t472 * t465, -t472 * t464 + t473 * t465, 0, t480 * pkin(1) + pkin(12) + 0 + (t472 * t479 - t473 * t478) * pkin(3); 0, 0, 0, 1;];
	Tc_mdh = t1;
end