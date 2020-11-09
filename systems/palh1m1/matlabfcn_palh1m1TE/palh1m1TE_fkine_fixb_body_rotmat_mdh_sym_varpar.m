% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh1m1TE (for one body)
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
% Datum: 2020-11-07 12:56
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh1m1TE_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(4,1),uint8(0),zeros(23,1)}
assert(isreal(qJ) && all(size(qJ) == [4 1]), ...
  'palh1m1TE_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [4x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh1m1TE_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [23 1]), ...
  'palh1m1TE_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [23x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:37:48
	% EndTime: 2020-11-07 12:37:48
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:37:48
	% EndTime: 2020-11-07 12:37:48
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t376 = cos(qJ(1));
	t375 = sin(qJ(1));
	t1 = [t376, -t375, 0, 0; t375, t376, 0, 0; 0, 0, 1, pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:37:48
	% EndTime: 2020-11-07 12:37:48
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (9->9), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t380 = cos(qJ(1));
	t379 = cos(qJ(2));
	t378 = sin(qJ(1));
	t377 = sin(qJ(2));
	t1 = [-t380 * t377, -t380 * t379, t378, t380 * pkin(16) + 0; -t378 * t377, -t378 * t379, -t380, t378 * pkin(16) + 0; t379, -t377, 0, pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:37:48
	% EndTime: 2020-11-07 12:37:48
	% DurationCPUTime: 0.09s
	% Computational Cost: add. (13->10), mult. (27->12), div. (0->0), fcn. (41->6), ass. (0->10)
	t382 = sin(qJ(2));
	t389 = -pkin(1) * t382 + pkin(16);
	t381 = sin(qJ(3));
	t384 = cos(qJ(3));
	t385 = cos(qJ(2));
	t388 = t385 * t381 + t382 * t384;
	t387 = -t382 * t381 + t385 * t384;
	t386 = cos(qJ(1));
	t383 = sin(qJ(1));
	t1 = [t387 * t386, -t388 * t386, t383, t389 * t386 + 0; t387 * t383, -t388 * t383, -t386, t389 * t383 + 0; t388, t387, 0, t385 * pkin(1) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:37:48
	% EndTime: 2020-11-07 12:37:50
	% DurationCPUTime: 1.31s
	% Computational Cost: add. (16819->58), mult. (25272->81), div. (1200->4), fcn. (16001->16), ass. (0->49)
	t441 = -pkin(8) - pkin(3);
	t440 = -pkin(8) + pkin(3);
	t439 = -pkin(9) - pkin(11);
	t438 = -pkin(9) + pkin(11);
	t437 = cos(pkin(19));
	t436 = sin(pkin(19));
	t435 = cos(pkin(21));
	t434 = sin(pkin(21));
	t433 = pkin(23) + pkin(22);
	t401 = sin(qJ(2));
	t432 = -pkin(1) * t401 + pkin(16);
	t431 = cos(t433);
	t430 = sin(t433);
	t400 = sin(qJ(3));
	t403 = cos(qJ(3));
	t404 = cos(qJ(2));
	t398 = t400 * t404 + t401 * t403;
	t399 = -t400 * t401 + t403 * t404;
	t429 = pkin(7) * (t401 * t437 - t404 * t436);
	t428 = pkin(7) * (t401 * t436 + t404 * t437);
	t427 = -t429 + pkin(1);
	t426 = (-0.2e1 * t429 + pkin(1)) * pkin(1);
	t425 = pkin(7) ^ 2 + t426;
	t424 = 0.1e1 / pkin(3) / t425;
	t423 = pkin(3) ^ 2 - pkin(8) ^ 2 + t425;
	t422 = sqrt(-((pkin(7) - t441) * (pkin(7) + t441) + t426) * ((pkin(7) - t440) * (pkin(7) + t440) + t426));
	t421 = (t422 * t427 + t423 * t428) * t424;
	t420 = -(-t422 * t428 + t423 * t427) * t424 / 0.2e1;
	t419 = t400 * t420 - t403 * t421 / 0.2e1;
	t418 = t403 * t420 + t400 * t421 / 0.2e1;
	t417 = pkin(4) * (t418 * t430 + t419 * t431);
	t416 = pkin(4) * (t418 * t431 - t419 * t430);
	t415 = -t417 + pkin(5);
	t414 = (-0.2e1 * t417 + pkin(5)) * pkin(5);
	t413 = pkin(4) ^ 2 + t414;
	t412 = 0.1e1 / pkin(11) / t413;
	t411 = -pkin(9) ^ 2 + pkin(11) ^ 2 + t413;
	t410 = sqrt(-((pkin(4) - t439) * (pkin(4) + t439) + t414) * ((pkin(4) - t438) * (pkin(4) + t438) + t414));
	t409 = (-t410 * t416 + t411 * t415) * t412;
	t408 = (t410 * t415 + t411 * t416) * t412 / 0.2e1;
	t405 = cos(qJ(1));
	t402 = sin(qJ(1));
	t397 = t398 * t405;
	t396 = t399 * t405;
	t395 = t398 * t402;
	t394 = t399 * t402;
	t391 = -t435 * t409 / 0.2e1 + t434 * t408;
	t390 = t434 * t409 / 0.2e1 + t435 * t408;
	t1 = [-t390 * t397 + t391 * t396, -t390 * t396 - t391 * t397, t402, t396 * pkin(5) + t405 * t432 + 0; -t390 * t395 + t391 * t394, -t390 * t394 - t391 * t395, -t405, t394 * pkin(5) + t402 * t432 + 0; t390 * t399 + t391 * t398, -t390 * t398 + t391 * t399, 0, pkin(1) * t404 + pkin(5) * t398 + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:37:50
	% EndTime: 2020-11-07 12:37:52
	% DurationCPUTime: 2.66s
	% Computational Cost: add. (42038->71), mult. (63166->97), div. (3000->4), fcn. (39977->18), ass. (0->57)
	t501 = -pkin(8) - pkin(3);
	t500 = -pkin(8) + pkin(3);
	t499 = -pkin(9) - pkin(11);
	t498 = -pkin(9) + pkin(11);
	t497 = cos(pkin(19));
	t496 = sin(pkin(19));
	t495 = cos(pkin(21));
	t494 = sin(pkin(21));
	t493 = pkin(23) + pkin(22);
	t460 = sin(qJ(2));
	t492 = -pkin(1) * t460 + pkin(16);
	t491 = cos(t493);
	t490 = sin(t493);
	t459 = sin(qJ(3));
	t463 = cos(qJ(3));
	t464 = cos(qJ(2));
	t456 = t464 * t459 + t460 * t463;
	t457 = -t460 * t459 + t464 * t463;
	t489 = pkin(7) * (t460 * t497 - t464 * t496);
	t488 = pkin(7) * (t460 * t496 + t464 * t497);
	t487 = -t489 + pkin(1);
	t486 = (-0.2e1 * t489 + pkin(1)) * pkin(1);
	t485 = pkin(7) ^ 2 + t486;
	t484 = 0.1e1 / pkin(3) / t485;
	t483 = pkin(3) ^ 2 - pkin(8) ^ 2 + t485;
	t482 = sqrt(-((pkin(7) - t501) * (pkin(7) + t501) + t486) * ((pkin(7) - t500) * (pkin(7) + t500) + t486));
	t481 = (t487 * t482 + t483 * t488) * t484;
	t480 = -(-t482 * t488 + t487 * t483) * t484 / 0.2e1;
	t479 = t459 * t480 - t463 * t481 / 0.2e1;
	t478 = t463 * t480 + t459 * t481 / 0.2e1;
	t477 = pkin(4) * (t490 * t478 + t491 * t479);
	t476 = pkin(4) * (t491 * t478 - t490 * t479);
	t475 = -t477 + pkin(5);
	t474 = (-0.2e1 * t477 + pkin(5)) * pkin(5);
	t473 = pkin(4) ^ 2 + t474;
	t472 = 0.1e1 / pkin(11) / t473;
	t471 = -pkin(9) ^ 2 + pkin(11) ^ 2 + t473;
	t470 = sqrt(-((pkin(4) - t499) * (pkin(4) + t499) + t474) * ((pkin(4) - t498) * (pkin(4) + t498) + t474));
	t469 = (-t470 * t476 + t475 * t471) * t472;
	t468 = (t475 * t470 + t471 * t476) * t472 / 0.2e1;
	t465 = cos(qJ(1));
	t462 = cos(qJ(4));
	t461 = sin(qJ(1));
	t458 = sin(qJ(4));
	t455 = t456 * t465;
	t454 = t457 * t465;
	t453 = t456 * t461;
	t452 = t457 * t461;
	t449 = -t495 * t469 / 0.2e1 + t494 * t468;
	t448 = t494 * t469 / 0.2e1 + t495 * t468;
	t447 = t457 * t448 + t456 * t449;
	t446 = -t456 * t448 + t457 * t449;
	t445 = -t455 * t448 + t454 * t449;
	t444 = -t454 * t448 - t455 * t449;
	t443 = -t453 * t448 + t452 * t449;
	t442 = -t452 * t448 - t453 * t449;
	t1 = [t445 * t462 + t461 * t458, -t445 * t458 + t461 * t462, -t444, t454 * pkin(5) + t445 * pkin(10) - t444 * pkin(12) + t492 * t465 + 0; t443 * t462 - t465 * t458, -t443 * t458 - t465 * t462, -t442, t452 * pkin(5) + t443 * pkin(10) - t442 * pkin(12) + t492 * t461 + 0; t447 * t462, -t447 * t458, -t446, t464 * pkin(1) + t456 * pkin(5) + t447 * pkin(10) - t446 * pkin(12) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:37:52
	% EndTime: 2020-11-07 12:37:52
	% DurationCPUTime: 0.08s
	% Computational Cost: add. (335->27), mult. (510->34), div. (24->2), fcn. (332->10), ass. (0->23)
	t532 = -pkin(8) - pkin(3);
	t531 = -pkin(8) + pkin(3);
	t530 = sin(pkin(18));
	t513 = sin(qJ(2));
	t515 = sin(pkin(19));
	t516 = cos(qJ(2));
	t518 = cos(pkin(19));
	t529 = pkin(1) * (t513 * t518 - t516 * t515);
	t528 = pkin(1) * (t513 * t515 + t516 * t518);
	t526 = pkin(1) ^ 2 - 0.2e1 * pkin(7) * t529;
	t524 = pkin(7) ^ 2 + t526;
	t527 = 0.1e1 / t524 / pkin(8);
	t525 = cos(pkin(18)) / 0.2e1;
	t506 = sqrt(-((pkin(7) - t532) * (pkin(7) + t532) + t526) * ((pkin(7) - t531) * (pkin(7) + t531) + t526));
	t507 = -pkin(3) ^ 2 + pkin(8) ^ 2 + t524;
	t509 = -pkin(7) + t529;
	t523 = -t509 * t506 + t507 * t528;
	t522 = -t506 * t528 - t509 * t507;
	t517 = cos(qJ(1));
	t514 = sin(qJ(1));
	t503 = (t523 * t525 + t522 * t530 / 0.2e1) * t527;
	t502 = (t522 * t525 - t530 * t523 / 0.2e1) * t527;
	t1 = [t517 * t502, -t517 * t503, t514, -t517 * pkin(15) + 0; t514 * t502, -t514 * t503, -t517, -t514 * pkin(15) + 0; t503, t502, 0, -pkin(17) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 7
	% From fkine_7_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:37:52
	% EndTime: 2020-11-07 12:37:52
	% DurationCPUTime: 0.10s
	% Computational Cost: add. (673->30), mult. (1035->39), div. (48->2), fcn. (677->10), ass. (0->26)
	t560 = -pkin(8) - pkin(3);
	t559 = -pkin(8) + pkin(3);
	t558 = cos(pkin(19));
	t557 = sin(pkin(19));
	t556 = cos(pkin(23));
	t555 = sin(pkin(23));
	t537 = sin(qJ(2));
	t554 = -pkin(1) * t537 + pkin(16);
	t539 = cos(qJ(2));
	t551 = pkin(7) * (t537 * t558 - t539 * t557);
	t548 = (-0.2e1 * t551 + pkin(1)) * pkin(1);
	t544 = sqrt(-((pkin(7) - t560) * (pkin(7) + t560) + t548) * ((pkin(7) - t559) * (pkin(7) + t559) + t548));
	t547 = pkin(7) ^ 2 + t548;
	t545 = pkin(3) ^ 2 - pkin(8) ^ 2 + t547;
	t546 = 0.1e1 / pkin(3) / t547;
	t549 = -t551 + pkin(1);
	t550 = pkin(7) * (t537 * t557 + t539 * t558);
	t542 = (t549 * t544 + t545 * t550) * t546 / 0.2e1;
	t543 = (-t544 * t550 + t549 * t545) * t546;
	t533 = -t556 * t543 / 0.2e1 + t555 * t542;
	t534 = t556 * t542 + t555 * t543 / 0.2e1;
	t553 = t539 * t533 - t537 * t534;
	t552 = -t537 * t533 - t539 * t534;
	t540 = cos(qJ(1));
	t538 = sin(qJ(1));
	t1 = [t552 * t540, -t553 * t540, t538, t554 * t540 + 0; t552 * t538, -t553 * t538, -t540, t554 * t538 + 0; t553, t552, 0, t539 * pkin(1) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 8
	% From fkine_8_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:37:52
	% EndTime: 2020-11-07 12:37:53
	% DurationCPUTime: 0.09s
	% Computational Cost: add. (334->26), mult. (514->34), div. (24->2), fcn. (336->10), ass. (0->23)
	t570 = sin(pkin(20));
	t571 = cos(pkin(20));
	t572 = sin(qJ(3));
	t575 = cos(qJ(3));
	t588 = pkin(6) * (-t575 * t570 - t572 * t571);
	t585 = -0.2e1 * pkin(1) * t588 + pkin(6) ^ 2;
	t590 = -pkin(2) + pkin(13);
	t591 = -pkin(2) - pkin(13);
	t563 = sqrt(-((pkin(1) - t591) * (pkin(1) + t591) + t585) * ((pkin(1) - t590) * (pkin(1) + t590) + t585));
	t584 = pkin(1) ^ 2 + t585;
	t564 = pkin(2) ^ 2 - pkin(13) ^ 2 + t584;
	t566 = -pkin(1) + t588;
	t587 = pkin(6) * (t572 * t570 - t575 * t571);
	t561 = -t563 * t587 - t566 * t564;
	t562 = -t566 * t563 + t564 * t587;
	t576 = cos(qJ(2));
	t586 = 0.1e1 / t584 / pkin(2);
	t589 = -sin(qJ(2)) / 0.2e1;
	t582 = (t576 * t561 / 0.2e1 + t562 * t589) * t586;
	t581 = (-t576 * t562 / 0.2e1 + t561 * t589) * t586;
	t577 = cos(qJ(1));
	t574 = sin(qJ(1));
	t1 = [t577 * t581, -t577 * t582, t574, t577 * pkin(16) + 0; t574 * t581, -t574 * t582, -t577, t574 * pkin(16) + 0; t582, t581, 0, pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 9
	% From fkine_9_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:37:53
	% EndTime: 2020-11-07 12:37:53
	% DurationCPUTime: 0.16s
	% Computational Cost: add. (958->36), mult. (1459->60), div. (84->3), fcn. (918->10), ass. (0->37)
	t608 = sin(pkin(20));
	t609 = cos(pkin(20));
	t610 = sin(qJ(3));
	t613 = cos(qJ(3));
	t631 = pkin(6) * (-t613 * t608 - t610 * t609);
	t625 = pkin(1) * t631;
	t605 = -0.2e1 * t625;
	t618 = pkin(6) ^ 2;
	t627 = t605 + t618;
	t636 = -pkin(2) + pkin(13);
	t637 = -pkin(2) - pkin(13);
	t600 = sqrt(-((pkin(1) - t637) * (pkin(1) + t637) + t627) * ((pkin(1) - t636) * (pkin(1) + t636) + t627));
	t619 = pkin(2) ^ 2;
	t626 = pkin(1) ^ 2 + t618;
	t624 = -pkin(13) ^ 2 + t626;
	t602 = t605 + t619 + t624;
	t604 = -pkin(1) + t631;
	t630 = pkin(6) * (t610 * t608 - t613 * t609);
	t598 = -t600 * t630 - t604 * t602;
	t599 = -t604 * t600 + t602 * t630;
	t614 = cos(qJ(2));
	t620 = 0.1e1 / pkin(2);
	t629 = 0.1e1 / (t605 + t626) * t620;
	t632 = -sin(qJ(2)) / 0.2e1;
	t638 = (t614 * t598 / 0.2e1 + t599 * t632) * t629;
	t635 = -t600 / 0.2e1;
	t634 = t600 / 0.2e1;
	t633 = -t619 / 0.2e1 + t624 / 0.2e1 - t625;
	t628 = 0.1e1 / pkin(13) * t620;
	t597 = (-t614 * t599 / 0.2e1 + t598 * t632) * t629;
	t615 = cos(qJ(1));
	t612 = sin(qJ(1));
	t595 = t615 * t638;
	t594 = t615 * t597;
	t593 = t612 * t638;
	t592 = t612 * t597;
	t1 = [(t594 * t633 - t595 * t635) * t628, (t594 * t634 - t595 * t633) * t628, t612, t594 * pkin(2) + t615 * pkin(16) + 0; (t592 * t633 - t593 * t635) * t628, (t592 * t634 - t593 * t633) * t628, -t615, t592 * pkin(2) + t612 * pkin(16) + 0; (t597 * t635 + t633 * t638) * t628, (t597 * t633 + t634 * t638) * t628, 0, pkin(2) * t638 + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 10
	% From fkine_10_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:37:53
	% EndTime: 2020-11-07 12:37:54
	% DurationCPUTime: 1.54s
	% Computational Cost: add. (18805->63), mult. (28315->93), div. (1344->4), fcn. (17931->18), ass. (0->55)
	t698 = -pkin(8) - pkin(3);
	t697 = -pkin(8) + pkin(3);
	t696 = -pkin(9) - pkin(11);
	t695 = -pkin(9) + pkin(11);
	t694 = cos(pkin(19));
	t693 = cos(qJ(3));
	t692 = sin(pkin(19));
	t691 = sin(qJ(3));
	t690 = cos(pkin(23));
	t689 = sin(pkin(23));
	t688 = pkin(23) + pkin(22);
	t655 = sin(qJ(2));
	t687 = -pkin(1) * t655 + pkin(16);
	t686 = cos(t688);
	t685 = sin(t688);
	t657 = cos(qJ(2));
	t684 = pkin(7) * (t655 * t694 - t657 * t692);
	t681 = (-0.2e1 * t684 + pkin(1)) * pkin(1);
	t677 = sqrt(-((pkin(7) - t698) * (pkin(7) + t698) + t681) * ((pkin(7) - t697) * (pkin(7) + t697) + t681));
	t680 = pkin(7) ^ 2 + t681;
	t678 = pkin(3) ^ 2 - pkin(8) ^ 2 + t680;
	t679 = 0.1e1 / pkin(3) / t680;
	t682 = -t684 + pkin(1);
	t683 = pkin(7) * (t655 * t692 + t657 * t694);
	t675 = (-t677 * t683 + t682 * t678) * t679;
	t673 = -t675 / 0.2e1;
	t676 = (t682 * t677 + t678 * t683) * t679;
	t674 = t676 / 0.2e1;
	t649 = t690 * t673 + t689 * t674;
	t650 = t690 * t674 + t689 * t675 / 0.2e1;
	t647 = t657 * t649 - t655 * t650;
	t648 = -t655 * t649 - t657 * t650;
	t672 = t693 * t673 + t691 * t674;
	t671 = t691 * t673 - t693 * t676 / 0.2e1;
	t670 = pkin(5) * (-t685 * t671 + t686 * t672);
	t669 = pkin(5) * (t686 * t671 + t685 * t672);
	t668 = t669 - pkin(4);
	t667 = -0.2e1 * pkin(4) * t669 + pkin(5) ^ 2;
	t666 = pkin(4) ^ 2 + t667;
	t665 = 0.1e1 / pkin(9) / t666;
	t664 = pkin(9) ^ 2 - pkin(11) ^ 2 + t666;
	t663 = sqrt(-((pkin(4) - t696) * (pkin(4) + t696) + t667) * ((pkin(4) - t695) * (pkin(4) + t695) + t667));
	t662 = (-t663 * t670 - t668 * t664) * t665;
	t661 = -(-t668 * t663 + t664 * t670) * t665 / 0.2e1;
	t658 = cos(qJ(1));
	t656 = sin(qJ(1));
	t654 = cos(pkin(22));
	t653 = sin(pkin(22));
	t646 = t647 * t658;
	t645 = t648 * t658;
	t644 = t647 * t656;
	t643 = t648 * t656;
	t640 = -t654 * t662 / 0.2e1 + t653 * t661;
	t639 = t653 * t662 / 0.2e1 + t654 * t661;
	t1 = [-t639 * t646 + t640 * t645, -t639 * t645 - t640 * t646, t656, 0 + t687 * t658 + (t645 * t654 + t646 * t653) * pkin(4); -t639 * t644 + t640 * t643, -t639 * t643 - t640 * t644, -t658, 0 + t687 * t656 + (t643 * t654 + t644 * t653) * pkin(4); t639 * t648 + t640 * t647, -t647 * t639 + t648 * t640, 0, t657 * pkin(1) + pkin(14) + 0 + (t647 * t654 - t648 * t653) * pkin(4); 0, 0, 0, 1;];
	Tc_mdh = t1;
end