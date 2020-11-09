% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh1m1DE1 (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [4x1]
%   Generalized joint coordinates (joint angles)
% link_index [1x1 uint8]
%   index of the body frame to be returned (0=base).
% pkin [23x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[AB,AM,BC,BE,BG,BL,DA,DC,EP,GH,GP,HW,ML,OT2,T1D,T2A,T2T1,phi1,phi2,phi312,phi413,phi710,phi711]';
% 
% Output:
% Tc_mdh [4x4]
%   homogenous transformation matrices for the body frame of "link_index"

% Quelle: HybrDyn-Toolbox
% Datum: 2020-11-07 13:56
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh1m1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(4,1),uint8(0),zeros(23,1)}
assert(isreal(qJ) && all(size(qJ) == [4 1]), ...
  'palh1m1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [4x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh1m1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [23 1]), ...
  'palh1m1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [23x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 13:00:12
	% EndTime: 2020-11-07 13:00:12
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 13:00:12
	% EndTime: 2020-11-07 13:00:12
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t379 = cos(qJ(1));
	t378 = sin(qJ(1));
	t1 = [t379, -t378, 0, 0; t378, t379, 0, 0; 0, 0, 1, pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 13:00:12
	% EndTime: 2020-11-07 13:00:12
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (9->9), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t383 = cos(qJ(1));
	t382 = cos(qJ(2));
	t381 = sin(qJ(1));
	t380 = sin(qJ(2));
	t1 = [-t383 * t380, -t383 * t382, t381, t383 * pkin(16) + 0; -t381 * t380, -t381 * t382, -t383, t381 * pkin(16) + 0; t382, -t380, 0, pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 13:00:12
	% EndTime: 2020-11-07 13:00:12
	% DurationCPUTime: 0.06s
	% Computational Cost: add. (13->10), mult. (27->12), div. (0->0), fcn. (41->6), ass. (0->10)
	t385 = sin(qJ(2));
	t392 = -pkin(1) * t385 + pkin(16);
	t384 = sin(qJ(3));
	t387 = cos(qJ(3));
	t388 = cos(qJ(2));
	t391 = t388 * t384 + t385 * t387;
	t390 = -t385 * t384 + t388 * t387;
	t389 = cos(qJ(1));
	t386 = sin(qJ(1));
	t1 = [t390 * t389, -t391 * t389, t386, t392 * t389 + 0; t390 * t386, -t391 * t386, -t389, t392 * t386 + 0; t391, t390, 0, t388 * pkin(1) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 13:00:12
	% EndTime: 2020-11-07 13:00:14
	% DurationCPUTime: 1.82s
	% Computational Cost: add. (33607->58), mult. (50472->81), div. (2400->4), fcn. (31937->19), ass. (0->51)
	t457 = -pkin(8) - pkin(3);
	t456 = -pkin(8) + pkin(3);
	t455 = -pkin(9) - pkin(11);
	t454 = -pkin(9) + pkin(11);
	t453 = sin(pkin(21)) / 0.2e1;
	t431 = cos(qJ(3));
	t452 = -t431 / 0.2e1;
	t428 = sin(qJ(2));
	t430 = sin(pkin(19));
	t432 = cos(qJ(2));
	t434 = cos(pkin(19));
	t449 = pkin(7) * (t428 * t434 - t432 * t430);
	t444 = (-0.2e1 * t449 + pkin(1)) * pkin(1);
	t409 = sqrt(-((pkin(7) - t457) * (pkin(7) + t457) + t444) * ((pkin(7) - t456) * (pkin(7) + t456) + t444));
	t442 = pkin(7) ^ 2 + t444;
	t410 = pkin(3) ^ 2 - pkin(8) ^ 2 + t442;
	t416 = pkin(1) - t449;
	t448 = pkin(7) * (t428 * t430 + t432 * t434);
	t407 = -t409 * t448 + t416 * t410;
	t408 = t416 * t409 + t410 * t448;
	t427 = sin(qJ(3));
	t446 = 0.1e1 / t442 / pkin(3);
	t405 = (-t427 * t407 / 0.2e1 + t408 * t452) * t446;
	t406 = (t407 * t452 + t427 * t408 / 0.2e1) * t446;
	t424 = pkin(23) + pkin(22);
	t422 = sin(t424);
	t423 = cos(t424);
	t451 = pkin(4) * (t423 * t405 + t422 * t406);
	t450 = pkin(4) * (-t422 * t405 + t423 * t406);
	t445 = (-0.2e1 * t451 + pkin(5)) * pkin(5);
	t443 = pkin(4) ^ 2 + t445;
	t447 = 0.1e1 / t443 / pkin(11);
	t441 = -pkin(1) * t428 + pkin(16);
	t419 = t432 * t427 + t428 * t431;
	t420 = -t428 * t427 + t432 * t431;
	t433 = cos(qJ(1));
	t429 = sin(qJ(1));
	t426 = cos(pkin(21));
	t415 = t419 * t433;
	t414 = t420 * t433;
	t413 = t419 * t429;
	t412 = t420 * t429;
	t401 = pkin(5) - t451;
	t399 = -pkin(9) ^ 2 + pkin(11) ^ 2 + t443;
	t398 = sqrt(-((pkin(4) - t455) * (pkin(4) + t455) + t445) * ((pkin(4) - t454) * (pkin(4) + t454) + t445));
	t397 = t401 * t398 + t399 * t450;
	t396 = -t398 * t450 + t401 * t399;
	t395 = atan2((t396 * t453 + t397 * t426 / 0.2e1) * t447, (-t396 * t426 / 0.2e1 + t397 * t453) * t447);
	t394 = cos(t395);
	t393 = sin(t395);
	t1 = [-t415 * t393 + t414 * t394, -t414 * t393 - t415 * t394, t429, t414 * pkin(5) + t441 * t433 + 0; -t413 * t393 + t412 * t394, -t412 * t393 - t413 * t394, -t433, t412 * pkin(5) + t441 * t429 + 0; t420 * t393 + t419 * t394, -t419 * t393 + t420 * t394, 0, t432 * pkin(1) + t419 * pkin(5) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 13:00:14
	% EndTime: 2020-11-07 13:00:18
	% DurationCPUTime: 4.66s
	% Computational Cost: add. (84008->68), mult. (126166->97), div. (6000->4), fcn. (79817->21), ass. (0->59)
	t530 = -pkin(8) - pkin(3);
	t529 = -pkin(8) + pkin(3);
	t528 = -pkin(9) - pkin(11);
	t527 = -pkin(9) + pkin(11);
	t526 = sin(pkin(21)) / 0.2e1;
	t504 = cos(qJ(3));
	t525 = -t504 / 0.2e1;
	t500 = sin(qJ(2));
	t502 = sin(pkin(19));
	t505 = cos(qJ(2));
	t507 = cos(pkin(19));
	t522 = pkin(7) * (t500 * t507 - t502 * t505);
	t517 = (-0.2e1 * t522 + pkin(1)) * pkin(1);
	t480 = sqrt(-((pkin(7) - t530) * (pkin(7) + t530) + t517) * ((pkin(7) - t529) * (pkin(7) + t529) + t517));
	t515 = pkin(7) ^ 2 + t517;
	t481 = pkin(3) ^ 2 - pkin(8) ^ 2 + t515;
	t487 = pkin(1) - t522;
	t521 = pkin(7) * (t500 * t502 + t505 * t507);
	t478 = -t480 * t521 + t481 * t487;
	t479 = t480 * t487 + t481 * t521;
	t499 = sin(qJ(3));
	t519 = 0.1e1 / t515 / pkin(3);
	t476 = (-t499 * t478 / 0.2e1 + t479 * t525) * t519;
	t477 = (t478 * t525 + t499 * t479 / 0.2e1) * t519;
	t495 = pkin(23) + pkin(22);
	t493 = sin(t495);
	t494 = cos(t495);
	t524 = pkin(4) * (t476 * t494 + t477 * t493);
	t523 = pkin(4) * (-t476 * t493 + t477 * t494);
	t518 = (-0.2e1 * t524 + pkin(5)) * pkin(5);
	t516 = pkin(4) ^ 2 + t518;
	t520 = 0.1e1 / t516 / pkin(11);
	t514 = -pkin(1) * t500 + pkin(16);
	t490 = t499 * t505 + t500 * t504;
	t491 = -t499 * t500 + t504 * t505;
	t506 = cos(qJ(1));
	t503 = cos(qJ(4));
	t501 = sin(qJ(1));
	t498 = sin(qJ(4));
	t497 = cos(pkin(21));
	t486 = t490 * t506;
	t485 = t491 * t506;
	t484 = t490 * t501;
	t483 = t491 * t501;
	t472 = pkin(5) - t524;
	t470 = -pkin(9) ^ 2 + pkin(11) ^ 2 + t516;
	t469 = sqrt(-((pkin(4) - t528) * (pkin(4) + t528) + t518) * ((pkin(4) - t527) * (pkin(4) + t527) + t518));
	t468 = t469 * t472 + t470 * t523;
	t467 = -t469 * t523 + t470 * t472;
	t466 = atan2((t467 * t526 + t468 * t497 / 0.2e1) * t520, (-t467 * t497 / 0.2e1 + t468 * t526) * t520);
	t465 = cos(t466);
	t464 = sin(t466);
	t463 = t464 * t491 + t465 * t490;
	t462 = t464 * t490 - t465 * t491;
	t461 = -t464 * t486 + t465 * t485;
	t460 = t464 * t485 + t465 * t486;
	t459 = -t464 * t484 + t465 * t483;
	t458 = t464 * t483 + t465 * t484;
	t1 = [t461 * t503 + t498 * t501, -t461 * t498 + t501 * t503, t460, pkin(5) * t485 + pkin(10) * t461 + pkin(12) * t460 + t514 * t506 + 0; t459 * t503 - t498 * t506, -t459 * t498 - t503 * t506, t458, pkin(5) * t483 + pkin(10) * t459 + pkin(12) * t458 + t514 * t501 + 0; t463 * t503, -t463 * t498, t462, pkin(1) * t505 + pkin(5) * t490 + pkin(10) * t463 + pkin(12) * t462 + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 13:00:18
	% EndTime: 2020-11-07 13:00:18
	% DurationCPUTime: 0.13s
	% Computational Cost: add. (667->27), mult. (1014->34), div. (48->2), fcn. (668->13), ass. (0->24)
	t561 = -pkin(8) - pkin(3);
	t560 = -pkin(8) + pkin(3);
	t559 = cos(pkin(18)) / 0.2e1;
	t543 = sin(qJ(2));
	t545 = sin(pkin(19));
	t547 = cos(qJ(2));
	t549 = cos(pkin(19));
	t558 = pkin(1) * (t543 * t549 - t547 * t545);
	t557 = pkin(1) * (t543 * t545 + t547 * t549);
	t555 = pkin(1) ^ 2 - 0.2e1 * pkin(7) * t558;
	t554 = pkin(7) ^ 2 + t555;
	t556 = 0.1e1 / t554 / pkin(8);
	t548 = cos(qJ(1));
	t546 = sin(pkin(18));
	t544 = sin(qJ(1));
	t539 = -pkin(7) + t558;
	t537 = -pkin(3) ^ 2 + pkin(8) ^ 2 + t554;
	t536 = sqrt(-((pkin(7) - t561) * (pkin(7) + t561) + t555) * ((pkin(7) - t560) * (pkin(7) + t560) + t555));
	t535 = -t539 * t536 + t537 * t557;
	t534 = -t536 * t557 - t539 * t537;
	t533 = atan2((t535 * t559 + t534 * t546 / 0.2e1) * t556, (t534 * t559 - t546 * t535 / 0.2e1) * t556);
	t532 = cos(t533);
	t531 = sin(t533);
	t1 = [t548 * t532, -t548 * t531, t544, -t548 * pkin(15) + 0; t544 * t532, -t544 * t531, -t548, -t544 * pkin(15) + 0; t531, t532, 0, -pkin(17) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 7
	% From fkine_7_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 13:00:18
	% EndTime: 2020-11-07 13:00:19
	% DurationCPUTime: 0.14s
	% Computational Cost: add. (1333->29), mult. (2043->39), div. (96->2), fcn. (1349->13), ass. (0->27)
	t595 = -pkin(8) - pkin(3);
	t594 = -pkin(8) + pkin(3);
	t593 = sin(pkin(23)) / 0.2e1;
	t576 = sin(qJ(2));
	t578 = sin(pkin(19));
	t579 = cos(qJ(2));
	t581 = cos(pkin(19));
	t592 = pkin(7) * (t576 * t581 - t579 * t578);
	t591 = pkin(7) * (t576 * t578 + t579 * t581);
	t589 = (-0.2e1 * t592 + pkin(1)) * pkin(1);
	t588 = pkin(7) ^ 2 + t589;
	t590 = 0.1e1 / t588 / pkin(3);
	t587 = -pkin(1) * t576 + pkin(16);
	t567 = sqrt(-((pkin(7) - t595) * (pkin(7) + t595) + t589) * ((pkin(7) - t594) * (pkin(7) + t594) + t589));
	t568 = pkin(3) ^ 2 - pkin(8) ^ 2 + t588;
	t570 = pkin(1) - t592;
	t565 = -t567 * t591 + t570 * t568;
	t566 = t570 * t567 + t568 * t591;
	t575 = cos(pkin(23));
	t564 = atan2((t575 * t566 / 0.2e1 + t565 * t593) * t590, (-t575 * t565 / 0.2e1 + t566 * t593) * t590);
	t562 = sin(t564);
	t563 = cos(t564);
	t586 = -t579 * t562 - t576 * t563;
	t585 = t576 * t562 - t579 * t563;
	t580 = cos(qJ(1));
	t577 = sin(qJ(1));
	t1 = [t586 * t580, t585 * t580, t577, t587 * t580 + 0; t586 * t577, t585 * t577, -t580, t587 * t577 + 0; -t585, t586, 0, t579 * pkin(1) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 8
	% From fkine_8_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 13:00:19
	% EndTime: 2020-11-07 13:00:19
	% DurationCPUTime: 0.14s
	% Computational Cost: add. (658->25), mult. (1006->32), div. (48->1), fcn. (672->13), ass. (0->24)
	t625 = -pkin(2) - pkin(13);
	t624 = -pkin(2) + pkin(13);
	t606 = sin(pkin(20));
	t607 = cos(pkin(20));
	t608 = sin(qJ(3));
	t611 = cos(qJ(3));
	t623 = pkin(6) * (-t606 * t611 - t607 * t608);
	t622 = pkin(6) * (t606 * t608 - t607 * t611);
	t621 = -0.2e1 * pkin(1) * t623 + pkin(6) ^ 2;
	t620 = pkin(1) ^ 2 + t621;
	t619 = 0.1e1 / t620 / pkin(2) / 0.2e1;
	t599 = sqrt(-((pkin(1) - t625) * (pkin(1) + t625) + t621) * ((pkin(1) - t624) * (pkin(1) + t624) + t621));
	t600 = pkin(2) ^ 2 - pkin(13) ^ 2 + t620;
	t602 = -pkin(1) + t623;
	t598 = atan2((-t599 * t602 + t600 * t622) * t619, (-t599 * t622 - t600 * t602) * t619);
	t596 = sin(t598);
	t597 = cos(t598);
	t609 = sin(qJ(2));
	t612 = cos(qJ(2));
	t618 = -t596 * t612 - t597 * t609;
	t617 = t596 * t609 - t597 * t612;
	t613 = cos(qJ(1));
	t610 = sin(qJ(1));
	t1 = [t618 * t613, t617 * t613, t610, pkin(16) * t613 + 0; t618 * t610, t617 * t610, -t613, pkin(16) * t610 + 0; -t617, t618, 0, pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 9
	% From fkine_9_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 13:00:19
	% EndTime: 2020-11-07 13:00:19
	% DurationCPUTime: 0.19s
	% Computational Cost: add. (1888->36), mult. (2851->50), div. (168->3), fcn. (1866->16), ass. (0->38)
	t670 = -pkin(2) - pkin(13);
	t669 = -pkin(2) + pkin(13);
	t668 = 0.1e1 / pkin(2) / 0.2e1;
	t645 = sin(pkin(20));
	t646 = cos(pkin(20));
	t647 = sin(qJ(3));
	t650 = cos(qJ(3));
	t667 = pkin(6) * (-t650 * t645 - t647 * t646);
	t666 = pkin(6) * (t647 * t645 - t650 * t646);
	t663 = pkin(1) * t667;
	t642 = -0.2e1 * t663;
	t655 = pkin(6) ^ 2;
	t665 = t642 + t655;
	t664 = pkin(1) ^ 2 + t655;
	t662 = -pkin(13) ^ 2 + t664;
	t661 = 0.1e1 / (t642 + t664) * t668;
	t660 = 0.1e1 / pkin(13) * t668;
	t638 = sqrt(-((pkin(1) - t670) * (pkin(1) + t670) + t665) * ((pkin(1) - t669) * (pkin(1) + t669) + t665));
	t656 = pkin(2) ^ 2;
	t639 = t642 + t656 + t662;
	t641 = -pkin(1) + t667;
	t634 = atan2((-t641 * t638 + t639 * t666) * t661, (-t638 * t666 - t641 * t639) * t661);
	t632 = sin(t634);
	t633 = cos(t634);
	t648 = sin(qJ(2));
	t651 = cos(qJ(2));
	t630 = -t651 * t632 - t648 * t633;
	t659 = t648 * t632 - t651 * t633;
	t652 = cos(qJ(1));
	t649 = sin(qJ(1));
	t637 = atan2(t638 * t660, (t656 - t662 + 0.2e1 * t663) * t660);
	t636 = cos(t637);
	t635 = sin(t637);
	t629 = t630 * t652;
	t628 = t659 * t652;
	t627 = t630 * t649;
	t626 = t659 * t649;
	t1 = [-t628 * t635 - t629 * t636, -t628 * t636 + t629 * t635, t649, t629 * pkin(2) + t652 * pkin(16) + 0; -t626 * t635 - t627 * t636, -t626 * t636 + t627 * t635, -t652, t627 * pkin(2) + t649 * pkin(16) + 0; -t630 * t635 + t636 * t659, -t630 * t636 - t635 * t659, 0, -pkin(2) * t659 + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 10
	% From fkine_10_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 13:00:19
	% EndTime: 2020-11-07 13:00:21
	% DurationCPUTime: 2.02s
	% Computational Cost: add. (37561->63), mult. (56515->93), div. (2688->3), fcn. (35883->24), ass. (0->57)
	t744 = -pkin(8) - pkin(3);
	t743 = -pkin(8) + pkin(3);
	t742 = -pkin(9) - pkin(11);
	t741 = -pkin(9) + pkin(11);
	t710 = sin(qJ(2));
	t712 = sin(pkin(19));
	t714 = cos(qJ(2));
	t716 = cos(pkin(19));
	t734 = pkin(7) * (t710 * t716 - t714 * t712);
	t730 = (-0.2e1 * t734 + pkin(1)) * pkin(1);
	t695 = sqrt(-((pkin(7) - t744) * (pkin(7) + t744) + t730) * ((pkin(7) - t743) * (pkin(7) + t743) + t730));
	t728 = pkin(7) ^ 2 + t730;
	t696 = pkin(3) ^ 2 - pkin(8) ^ 2 + t728;
	t698 = pkin(1) - t734;
	t733 = pkin(7) * (t710 * t712 + t714 * t716);
	t693 = -t695 * t733 + t698 * t696;
	t740 = -t693 / 0.2e1;
	t694 = t698 * t695 + t696 * t733;
	t739 = t694 / 0.2e1;
	t738 = sin(pkin(23)) / 0.2e1;
	t737 = -cos(qJ(3)) / 0.2e1;
	t709 = sin(qJ(3));
	t732 = 0.1e1 / t728 / pkin(3);
	t691 = (t694 * t737 + t709 * t740) * t732;
	t692 = (t693 * t737 + t709 * t739) * t732;
	t704 = pkin(23) + pkin(22);
	t702 = sin(t704);
	t703 = cos(t704);
	t736 = pkin(5) * (t703 * t691 + t702 * t692);
	t735 = pkin(5) * (-t702 * t691 + t703 * t692);
	t731 = -0.2e1 * pkin(4) * t736 + pkin(5) ^ 2;
	t729 = pkin(4) ^ 2 + t731;
	t727 = 0.1e1 / t729 / pkin(9) / 0.2e1;
	t726 = -pkin(1) * t710 + pkin(16);
	t707 = cos(pkin(23));
	t690 = atan2((t693 * t738 + t707 * t739) * t732, (t694 * t738 + t707 * t740) * t732);
	t688 = sin(t690);
	t689 = cos(t690);
	t680 = -t714 * t688 - t710 * t689;
	t725 = t710 * t688 - t714 * t689;
	t675 = sqrt(-((pkin(4) - t742) * (pkin(4) + t742) + t731) * ((pkin(4) - t741) * (pkin(4) + t741) + t731));
	t682 = pkin(9) ^ 2 - pkin(11) ^ 2 + t729;
	t684 = -pkin(4) + t736;
	t724 = atan2((-t684 * t675 + t682 * t735) * t727, (-t675 * t735 - t684 * t682) * t727);
	t723 = sin(t724);
	t715 = cos(qJ(1));
	t711 = sin(qJ(1));
	t708 = cos(pkin(22));
	t706 = sin(pkin(22));
	t679 = t680 * t715;
	t678 = t725 * t715;
	t677 = t680 * t711;
	t676 = t725 * t711;
	t674 = cos(t724);
	t672 = -t708 * t674 - t706 * t723;
	t671 = t706 * t674 - t708 * t723;
	t1 = [t678 * t671 + t679 * t672, -t671 * t679 + t678 * t672, t711, 0 + t726 * t715 + (-t678 * t706 + t679 * t708) * pkin(4); t671 * t676 + t672 * t677, -t671 * t677 + t672 * t676, -t715, 0 + t726 * t711 + (-t676 * t706 + t677 * t708) * pkin(4); t680 * t671 - t672 * t725, t671 * t725 + t680 * t672, 0, t714 * pkin(1) + pkin(14) + 0 + (-t680 * t706 - t708 * t725) * pkin(4); 0, 0, 0, 1;];
	Tc_mdh = t1;
end