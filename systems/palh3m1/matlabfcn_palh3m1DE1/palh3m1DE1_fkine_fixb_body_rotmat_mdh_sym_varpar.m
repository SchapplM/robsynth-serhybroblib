% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh3m1DE1 (for one body)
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
% Datum: 2020-11-07 15:59
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh3m1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(4,1),uint8(0),zeros(19,1)}
assert(isreal(qJ) && all(size(qJ) == [4 1]), ...
  'palh3m1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [4x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh3m1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [19 1]), ...
  'palh3m1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [19x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 15:06:50
	% EndTime: 2020-11-07 15:06:50
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 15:06:50
	% EndTime: 2020-11-07 15:06:50
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t284 = cos(qJ(1));
	t283 = sin(qJ(1));
	t1 = [t284, -t283, 0, 0; t283, t284, 0, 0; 0, 0, 1, pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 15:06:50
	% EndTime: 2020-11-07 15:06:50
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (6->6), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t288 = cos(qJ(1));
	t287 = cos(qJ(2));
	t286 = sin(qJ(1));
	t285 = sin(qJ(2));
	t1 = [t288 * t287, -t288 * t285, t286, t288 * pkin(13) + 0; t286 * t287, -t286 * t285, -t288, t286 * pkin(13) + 0; t285, t287, 0, pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 15:06:50
	% EndTime: 2020-11-07 15:06:50
	% DurationCPUTime: 0.06s
	% Computational Cost: add. (13->9), mult. (27->12), div. (0->0), fcn. (41->6), ass. (0->10)
	t293 = cos(qJ(2));
	t297 = pkin(1) * t293 + pkin(13);
	t289 = sin(qJ(3));
	t290 = sin(qJ(2));
	t292 = cos(qJ(3));
	t296 = t293 * t289 + t290 * t292;
	t295 = t290 * t289 - t293 * t292;
	t294 = cos(qJ(1));
	t291 = sin(qJ(1));
	t1 = [t295 * t294, t296 * t294, t291, t297 * t294 + 0; t295 * t291, t296 * t291, -t294, t297 * t291 + 0; -t296, t295, 0, t290 * pkin(1) + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 15:06:50
	% EndTime: 2020-11-07 15:06:52
	% DurationCPUTime: 1.72s
	% Computational Cost: add. (33607->58), mult. (50472->81), div. (2400->4), fcn. (31937->19), ass. (0->51)
	t363 = -pkin(6) - pkin(2);
	t362 = -pkin(6) + pkin(2);
	t361 = -pkin(8) - pkin(10);
	t360 = -pkin(8) + pkin(10);
	t359 = sin(pkin(17)) / 0.2e1;
	t332 = sin(qJ(3));
	t358 = t332 / 0.2e1;
	t333 = sin(qJ(2));
	t335 = sin(pkin(16));
	t337 = cos(qJ(2));
	t339 = cos(pkin(16));
	t355 = pkin(5) * (t333 * t335 - t337 * t339);
	t350 = (-0.2e1 * t355 + pkin(1)) * pkin(1);
	t314 = sqrt(-((pkin(5) - t363) * (pkin(5) + t363) + t350) * ((pkin(5) - t362) * (pkin(5) + t362) + t350));
	t348 = pkin(5) ^ 2 + t350;
	t315 = pkin(2) ^ 2 - pkin(6) ^ 2 + t348;
	t321 = pkin(1) - t355;
	t354 = pkin(5) * (t333 * t339 + t337 * t335);
	t312 = -t314 * t354 + t321 * t315;
	t313 = t321 * t314 + t315 * t354;
	t336 = cos(qJ(3));
	t352 = 0.1e1 / t348 / pkin(2);
	t310 = (-t312 * t336 / 0.2e1 + t313 * t358) * t352;
	t311 = (t313 * t336 / 0.2e1 + t312 * t358) * t352;
	t329 = pkin(18) + pkin(19);
	t327 = sin(t329);
	t328 = cos(t329);
	t357 = pkin(3) * (t327 * t310 - t328 * t311);
	t356 = pkin(3) * (-t328 * t310 - t327 * t311);
	t351 = (-0.2e1 * t356 + pkin(4)) * pkin(4);
	t349 = pkin(3) ^ 2 + t351;
	t353 = 0.1e1 / t349 / pkin(10);
	t347 = pkin(1) * t337 + pkin(13);
	t346 = t337 * t332 + t333 * t336;
	t323 = t333 * t332 - t337 * t336;
	t338 = cos(qJ(1));
	t334 = sin(qJ(1));
	t331 = cos(pkin(17));
	t320 = t323 * t338;
	t319 = t346 * t338;
	t318 = t323 * t334;
	t317 = t346 * t334;
	t306 = pkin(4) - t356;
	t304 = -pkin(8) ^ 2 + pkin(10) ^ 2 + t349;
	t303 = sqrt(-((pkin(3) - t361) * (pkin(3) + t361) + t351) * ((pkin(3) - t360) * (pkin(3) + t360) + t351));
	t302 = t306 * t303 + t304 * t357;
	t301 = -t303 * t357 + t306 * t304;
	t300 = atan2((t302 * t331 / 0.2e1 + t301 * t359) * t353, (-t301 * t331 / 0.2e1 + t302 * t359) * t353);
	t299 = cos(t300);
	t298 = sin(t300);
	t1 = [t319 * t298 + t320 * t299, -t320 * t298 + t319 * t299, t334, t320 * pkin(4) + t347 * t338 + 0; t317 * t298 + t318 * t299, -t318 * t298 + t317 * t299, -t338, t318 * pkin(4) + t347 * t334 + 0; t323 * t298 - t299 * t346, t298 * t346 + t323 * t299, 0, t333 * pkin(1) - pkin(4) * t346 + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 15:06:52
	% EndTime: 2020-11-07 15:06:56
	% DurationCPUTime: 4.36s
	% Computational Cost: add. (84008->68), mult. (126166->97), div. (6000->4), fcn. (79817->21), ass. (0->59)
	t437 = -pkin(6) - pkin(2);
	t436 = -pkin(6) + pkin(2);
	t435 = -pkin(8) - pkin(10);
	t434 = -pkin(8) + pkin(10);
	t433 = sin(pkin(17)) / 0.2e1;
	t405 = sin(qJ(3));
	t432 = t405 / 0.2e1;
	t406 = sin(qJ(2));
	t408 = sin(pkin(16));
	t411 = cos(qJ(2));
	t413 = cos(pkin(16));
	t429 = pkin(5) * (t406 * t408 - t411 * t413);
	t424 = (-0.2e1 * t429 + pkin(1)) * pkin(1);
	t386 = sqrt(-((pkin(5) - t437) * (pkin(5) + t437) + t424) * ((pkin(5) - t436) * (pkin(5) + t436) + t424));
	t422 = pkin(5) ^ 2 + t424;
	t387 = pkin(2) ^ 2 - pkin(6) ^ 2 + t422;
	t393 = pkin(1) - t429;
	t428 = pkin(5) * (t406 * t413 + t411 * t408);
	t384 = -t386 * t428 + t393 * t387;
	t385 = t393 * t386 + t387 * t428;
	t410 = cos(qJ(3));
	t426 = 0.1e1 / t422 / pkin(2);
	t382 = (-t384 * t410 / 0.2e1 + t385 * t432) * t426;
	t383 = (t385 * t410 / 0.2e1 + t384 * t432) * t426;
	t401 = pkin(18) + pkin(19);
	t399 = sin(t401);
	t400 = cos(t401);
	t431 = pkin(3) * (t399 * t382 - t400 * t383);
	t430 = pkin(3) * (-t400 * t382 - t399 * t383);
	t425 = (-0.2e1 * t430 + pkin(4)) * pkin(4);
	t423 = pkin(3) ^ 2 + t425;
	t427 = 0.1e1 / t423 / pkin(10);
	t421 = pkin(1) * t411 + pkin(13);
	t420 = t411 * t405 + t406 * t410;
	t395 = t406 * t405 - t411 * t410;
	t412 = cos(qJ(1));
	t409 = cos(qJ(4));
	t407 = sin(qJ(1));
	t404 = sin(qJ(4));
	t403 = cos(pkin(17));
	t392 = t395 * t412;
	t391 = t420 * t412;
	t390 = t395 * t407;
	t389 = t420 * t407;
	t378 = pkin(4) - t430;
	t376 = -pkin(8) ^ 2 + pkin(10) ^ 2 + t423;
	t375 = sqrt(-((pkin(3) - t435) * (pkin(3) + t435) + t425) * ((pkin(3) - t434) * (pkin(3) + t434) + t425));
	t374 = t378 * t375 + t376 * t431;
	t373 = -t375 * t431 + t378 * t376;
	t372 = atan2((t374 * t403 / 0.2e1 + t373 * t433) * t427, (-t373 * t403 / 0.2e1 + t374 * t433) * t427);
	t371 = cos(t372);
	t370 = sin(t372);
	t369 = t395 * t370 - t371 * t420;
	t368 = -t370 * t420 - t395 * t371;
	t367 = t391 * t370 + t392 * t371;
	t366 = t392 * t370 - t391 * t371;
	t365 = t389 * t370 + t390 * t371;
	t364 = t390 * t370 - t389 * t371;
	t1 = [t367 * t409 + t407 * t404, -t367 * t404 + t407 * t409, t366, t392 * pkin(4) + t367 * pkin(9) + t366 * pkin(11) + t412 * t421 + 0; t365 * t409 - t412 * t404, -t365 * t404 - t412 * t409, t364, t390 * pkin(4) + t365 * pkin(9) + t364 * pkin(11) + t407 * t421 + 0; t369 * t409, -t369 * t404, t368, t406 * pkin(1) - pkin(4) * t420 + t369 * pkin(9) + t368 * pkin(11) + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 15:06:56
	% EndTime: 2020-11-07 15:06:56
	% DurationCPUTime: 0.08s
	% Computational Cost: add. (667->27), mult. (1014->34), div. (48->2), fcn. (668->13), ass. (0->24)
	t468 = -pkin(6) - pkin(2);
	t467 = -pkin(6) + pkin(2);
	t466 = cos(pkin(15)) / 0.2e1;
	t450 = sin(qJ(2));
	t452 = sin(pkin(16));
	t454 = cos(qJ(2));
	t456 = cos(pkin(16));
	t465 = pkin(1) * (t450 * t452 - t454 * t456);
	t464 = pkin(1) * (t450 * t456 + t454 * t452);
	t462 = pkin(1) ^ 2 - 0.2e1 * pkin(5) * t465;
	t461 = pkin(5) ^ 2 + t462;
	t463 = 0.1e1 / t461 / pkin(6);
	t455 = cos(qJ(1));
	t453 = sin(pkin(15));
	t451 = sin(qJ(1));
	t446 = -pkin(5) + t465;
	t444 = -pkin(2) ^ 2 + pkin(6) ^ 2 + t461;
	t443 = sqrt(-((pkin(5) - t468) * (pkin(5) + t468) + t462) * ((pkin(5) - t467) * (pkin(5) + t467) + t462));
	t442 = -t446 * t443 + t444 * t464;
	t441 = -t443 * t464 - t446 * t444;
	t440 = atan2((t442 * t466 - t441 * t453 / 0.2e1) * t463, (t441 * t466 + t442 * t453 / 0.2e1) * t463);
	t439 = cos(t440);
	t438 = sin(t440);
	t1 = [t455 * t439, -t455 * t438, t451, -t455 * pkin(7) + 0; t451 * t439, -t451 * t438, -t455, -t451 * pkin(7) + 0; t438, t439, 0, pkin(14) + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 7
	% From fkine_7_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 15:06:56
	% EndTime: 2020-11-07 15:06:56
	% DurationCPUTime: 0.19s
	% Computational Cost: add. (1333->30), mult. (2043->39), div. (96->2), fcn. (1349->13), ass. (0->27)
	t502 = -pkin(6) - pkin(2);
	t501 = -pkin(6) + pkin(2);
	t500 = sin(pkin(19)) / 0.2e1;
	t483 = sin(qJ(2));
	t485 = sin(pkin(16));
	t486 = cos(qJ(2));
	t488 = cos(pkin(16));
	t499 = pkin(5) * (t483 * t485 - t486 * t488);
	t498 = pkin(5) * (t483 * t488 + t486 * t485);
	t496 = (-0.2e1 * t499 + pkin(1)) * pkin(1);
	t495 = pkin(5) ^ 2 + t496;
	t497 = 0.1e1 / t495 / pkin(2);
	t494 = pkin(1) * t486 + pkin(13);
	t474 = sqrt(-((pkin(5) - t502) * (pkin(5) + t502) + t496) * ((pkin(5) - t501) * (pkin(5) + t501) + t496));
	t475 = pkin(2) ^ 2 - pkin(6) ^ 2 + t495;
	t477 = pkin(1) - t499;
	t472 = -t474 * t498 + t477 * t475;
	t473 = t477 * t474 + t475 * t498;
	t482 = cos(pkin(19));
	t471 = atan2((t473 * t482 / 0.2e1 + t472 * t500) * t497, (-t472 * t482 / 0.2e1 + t473 * t500) * t497);
	t469 = sin(t471);
	t470 = cos(t471);
	t493 = t486 * t469 + t483 * t470;
	t492 = -t483 * t469 + t486 * t470;
	t487 = cos(qJ(1));
	t484 = sin(qJ(1));
	t1 = [t492 * t487, -t493 * t487, t484, t487 * t494 + 0; t492 * t484, -t493 * t484, -t487, t484 * t494 + 0; t493, t492, 0, t483 * pkin(1) + pkin(12) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 8
	% From fkine_8_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 15:06:56
	% EndTime: 2020-11-07 15:06:58
	% DurationCPUTime: 1.87s
	% Computational Cost: add. (37561->63), mult. (56515->93), div. (2688->3), fcn. (35883->24), ass. (0->57)
	t575 = -pkin(6) - pkin(2);
	t574 = -pkin(6) + pkin(2);
	t573 = -pkin(8) - pkin(10);
	t572 = -pkin(8) + pkin(10);
	t542 = sin(qJ(2));
	t544 = sin(pkin(16));
	t546 = cos(qJ(2));
	t548 = cos(pkin(16));
	t565 = pkin(5) * (t542 * t544 - t546 * t548);
	t561 = (-0.2e1 * t565 + pkin(1)) * pkin(1);
	t527 = sqrt(-((pkin(5) - t575) * (pkin(5) + t575) + t561) * ((pkin(5) - t574) * (pkin(5) + t574) + t561));
	t559 = pkin(5) ^ 2 + t561;
	t528 = pkin(2) ^ 2 - pkin(6) ^ 2 + t559;
	t530 = pkin(1) - t565;
	t564 = pkin(5) * (t542 * t548 + t546 * t544);
	t525 = -t527 * t564 + t530 * t528;
	t571 = -t525 / 0.2e1;
	t526 = t530 * t527 + t528 * t564;
	t570 = t526 / 0.2e1;
	t569 = sin(pkin(19)) / 0.2e1;
	t568 = sin(qJ(3)) / 0.2e1;
	t545 = cos(qJ(3));
	t563 = 0.1e1 / t559 / pkin(2);
	t523 = (t526 * t568 + t545 * t571) * t563;
	t524 = (t525 * t568 + t545 * t570) * t563;
	t536 = pkin(18) + pkin(19);
	t534 = sin(t536);
	t535 = cos(t536);
	t567 = pkin(4) * (t534 * t523 - t535 * t524);
	t566 = pkin(4) * (-t535 * t523 - t534 * t524);
	t562 = -0.2e1 * pkin(3) * t566 + pkin(4) ^ 2;
	t560 = pkin(3) ^ 2 + t562;
	t558 = 0.1e1 / t560 / pkin(8) / 0.2e1;
	t557 = pkin(1) * t546 + pkin(13);
	t539 = cos(pkin(19));
	t522 = atan2((t525 * t569 + t539 * t570) * t563, (t526 * t569 + t539 * t571) * t563);
	t520 = sin(t522);
	t521 = cos(t522);
	t513 = t546 * t520 + t542 * t521;
	t512 = -t542 * t520 + t546 * t521;
	t507 = sqrt(-((pkin(3) - t573) * (pkin(3) + t573) + t562) * ((pkin(3) - t572) * (pkin(3) + t572) + t562));
	t514 = pkin(8) ^ 2 - pkin(10) ^ 2 + t560;
	t516 = -pkin(3) + t566;
	t556 = atan2((-t516 * t507 + t514 * t567) * t558, (-t507 * t567 - t516 * t514) * t558);
	t555 = sin(t556);
	t547 = cos(qJ(1));
	t543 = sin(qJ(1));
	t540 = cos(pkin(18));
	t538 = sin(pkin(18));
	t511 = t512 * t547;
	t510 = t513 * t547;
	t509 = t512 * t543;
	t508 = t513 * t543;
	t506 = cos(t556);
	t504 = -t540 * t506 - t538 * t555;
	t503 = t538 * t506 - t540 * t555;
	t1 = [-t510 * t503 + t511 * t504, -t511 * t503 - t510 * t504, t543, 0 + t557 * t547 + (t510 * t538 + t511 * t540) * pkin(3); -t508 * t503 + t509 * t504, -t509 * t503 - t508 * t504, -t547, 0 + t557 * t543 + (t508 * t538 + t509 * t540) * pkin(3); t512 * t503 + t513 * t504, -t513 * t503 + t512 * t504, 0, t542 * pkin(1) + pkin(12) + 0 + (-t512 * t538 + t513 * t540) * pkin(3); 0, 0, 0, 1;];
	Tc_mdh = t1;
end