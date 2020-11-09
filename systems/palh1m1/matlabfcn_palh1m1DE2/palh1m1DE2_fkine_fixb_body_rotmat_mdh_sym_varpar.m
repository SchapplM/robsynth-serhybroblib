% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% palh1m1DE2 (for one body)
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
% Datum: 2020-11-07 14:24
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = palh1m1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(4,1),uint8(0),zeros(23,1)}
assert(isreal(qJ) && all(size(qJ) == [4 1]), ...
  'palh1m1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [4x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'palh1m1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [23 1]), ...
  'palh1m1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [23x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:00:27
	% EndTime: 2020-11-07 14:00:27
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:00:27
	% EndTime: 2020-11-07 14:00:27
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t357 = cos(qJ(1));
	t356 = sin(qJ(1));
	t1 = [t357, -t356, 0, 0; t356, t357, 0, 0; 0, 0, 1, pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:00:27
	% EndTime: 2020-11-07 14:00:27
	% DurationCPUTime: 0.06s
	% Computational Cost: add. (9->9), mult. (6->6), div. (0->0), fcn. (14->4), ass. (0->5)
	t361 = cos(qJ(1));
	t360 = cos(qJ(2));
	t359 = sin(qJ(1));
	t358 = sin(qJ(2));
	t1 = [-t361 * t358, -t361 * t360, t359, pkin(16) * t361 + 0; -t359 * t358, -t359 * t360, -t361, pkin(16) * t359 + 0; t360, -t358, 0, pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:00:27
	% EndTime: 2020-11-07 14:00:27
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (15->9), mult. (9->8), div. (0->0), fcn. (17->6), ass. (0->7)
	t367 = cos(qJ(1));
	t366 = sin(qJ(1));
	t365 = qJ(2) + qJ(3);
	t364 = cos(t365);
	t363 = sin(t365);
	t362 = -sin(qJ(2)) * pkin(1) + pkin(16);
	t1 = [t367 * t364, -t367 * t363, t366, t367 * t362 + 0; t366 * t364, -t366 * t363, -t367, t366 * t362 + 0; t363, t364, 0, cos(qJ(2)) * pkin(1) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:00:27
	% EndTime: 2020-11-07 14:00:28
	% DurationCPUTime: 1.04s
	% Computational Cost: add. (16815->53), mult. (25212->64), div. (1200->4), fcn. (15938->21), ass. (0->45)
	t427 = -pkin(8) - pkin(3);
	t426 = -pkin(8) + pkin(3);
	t425 = -pkin(9) - pkin(11);
	t424 = -pkin(9) + pkin(11);
	t423 = sin(pkin(21)) / 0.2e1;
	t422 = -cos(qJ(3)) / 0.2e1;
	t399 = sin(qJ(2));
	t401 = sin(pkin(19));
	t403 = cos(qJ(2));
	t405 = cos(pkin(19));
	t419 = pkin(7) * (t399 * t405 - t403 * t401);
	t414 = (-0.2e1 * t419 + pkin(1)) * pkin(1);
	t384 = sqrt(-((pkin(7) - t427) * (pkin(7) + t427) + t414) * ((pkin(7) - t426) * (pkin(7) + t426) + t414));
	t412 = pkin(7) ^ 2 + t414;
	t385 = pkin(3) ^ 2 - pkin(8) ^ 2 + t412;
	t387 = pkin(1) - t419;
	t418 = pkin(7) * (t399 * t401 + t403 * t405);
	t382 = -t384 * t418 + t387 * t385;
	t383 = t387 * t384 + t385 * t418;
	t398 = sin(qJ(3));
	t416 = 0.1e1 / t412 / pkin(3);
	t380 = (-t398 * t382 / 0.2e1 + t383 * t422) * t416;
	t381 = (t382 * t422 + t398 * t383 / 0.2e1) * t416;
	t394 = pkin(23) + pkin(22);
	t392 = sin(t394);
	t393 = cos(t394);
	t421 = pkin(4) * (t393 * t380 + t392 * t381);
	t420 = pkin(4) * (-t392 * t380 + t393 * t381);
	t415 = (-0.2e1 * t421 + pkin(5)) * pkin(5);
	t413 = pkin(4) ^ 2 + t415;
	t417 = 0.1e1 / t413 / pkin(11);
	t395 = qJ(2) + qJ(3);
	t404 = cos(qJ(1));
	t400 = sin(qJ(1));
	t397 = cos(pkin(21));
	t391 = pkin(5) * cos(t395) - t399 * pkin(1) + pkin(16);
	t376 = pkin(5) - t421;
	t374 = -pkin(9) ^ 2 + pkin(11) ^ 2 + t413;
	t373 = sqrt(-((pkin(4) - t425) * (pkin(4) + t425) + t415) * ((pkin(4) - t424) * (pkin(4) + t424) + t415));
	t372 = t376 * t373 + t374 * t420;
	t371 = -t373 * t420 + t376 * t374;
	t370 = atan2((t371 * t423 + t372 * t397 / 0.2e1) * t417, (-t371 * t397 / 0.2e1 + t372 * t423) * t417) + t395;
	t369 = cos(t370);
	t368 = sin(t370);
	t1 = [t404 * t369, -t404 * t368, t400, t404 * t391 + 0; t400 * t369, -t400 * t368, -t404, t400 * t391 + 0; t368, t369, 0, pkin(5) * sin(t395) + t403 * pkin(1) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:00:28
	% EndTime: 2020-11-07 14:00:30
	% DurationCPUTime: 2.11s
	% Computational Cost: add. (42024->60), mult. (63034->76), div. (3000->4), fcn. (39842->23), ass. (0->51)
	t494 = -pkin(8) - pkin(3);
	t493 = -pkin(8) + pkin(3);
	t492 = -pkin(9) - pkin(11);
	t491 = -pkin(9) + pkin(11);
	t490 = sin(pkin(21)) / 0.2e1;
	t489 = -cos(qJ(3)) / 0.2e1;
	t460 = sin(qJ(2));
	t462 = sin(pkin(19));
	t465 = cos(qJ(2));
	t467 = cos(pkin(19));
	t486 = pkin(7) * (t460 * t467 - t462 * t465);
	t477 = (-0.2e1 * t486 + pkin(1)) * pkin(1);
	t444 = sqrt(-((pkin(7) - t494) * (pkin(7) + t494) + t477) * ((pkin(7) - t493) * (pkin(7) + t493) + t477));
	t475 = pkin(7) ^ 2 + t477;
	t445 = pkin(3) ^ 2 - pkin(8) ^ 2 + t475;
	t447 = pkin(1) - t486;
	t485 = pkin(7) * (t460 * t462 + t465 * t467);
	t442 = -t444 * t485 + t445 * t447;
	t443 = t444 * t447 + t445 * t485;
	t459 = sin(qJ(3));
	t483 = 0.1e1 / t475 / pkin(3);
	t440 = (-t459 * t442 / 0.2e1 + t443 * t489) * t483;
	t441 = (t442 * t489 + t459 * t443 / 0.2e1) * t483;
	t454 = pkin(23) + pkin(22);
	t452 = sin(t454);
	t453 = cos(t454);
	t488 = pkin(4) * (t440 * t453 + t441 * t452);
	t487 = pkin(4) * (-t440 * t452 + t441 * t453);
	t478 = (-0.2e1 * t488 + pkin(5)) * pkin(5);
	t476 = pkin(4) ^ 2 + t478;
	t484 = 0.1e1 / t476 / pkin(11);
	t458 = sin(qJ(4));
	t461 = sin(qJ(1));
	t482 = t458 * t461;
	t466 = cos(qJ(1));
	t481 = t458 * t466;
	t463 = cos(qJ(4));
	t480 = t461 * t463;
	t479 = t463 * t466;
	t455 = qJ(2) + qJ(3);
	t433 = sqrt(-((pkin(4) - t492) * (pkin(4) + t492) + t478) * ((pkin(4) - t491) * (pkin(4) + t491) + t478));
	t434 = -pkin(9) ^ 2 + pkin(11) ^ 2 + t476;
	t436 = pkin(5) - t488;
	t431 = -t433 * t487 + t434 * t436;
	t432 = t433 * t436 + t434 * t487;
	t457 = cos(pkin(21));
	t430 = atan2((t431 * t490 + t432 * t457 / 0.2e1) * t484, (-t431 * t457 / 0.2e1 + t432 * t490) * t484) + t455;
	t428 = sin(t430);
	t429 = cos(t430);
	t474 = pkin(10) * t429 + pkin(12) * t428 + pkin(5) * cos(t455) - t460 * pkin(1) + pkin(16);
	t1 = [t429 * t479 + t482, -t429 * t481 + t480, t466 * t428, t474 * t466 + 0; t429 * t480 - t481, -t429 * t482 - t479, t461 * t428, t474 * t461 + 0; t428 * t463, -t428 * t458, -t429, t428 * pkin(10) - t429 * pkin(12) + pkin(5) * sin(t455) + t465 * pkin(1) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 6
	% From fkine_6_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:00:30
	% EndTime: 2020-11-07 14:00:30
	% DurationCPUTime: 0.09s
	% Computational Cost: add. (667->27), mult. (1014->34), div. (48->2), fcn. (668->13), ass. (0->24)
	t525 = -pkin(8) - pkin(3);
	t524 = -pkin(8) + pkin(3);
	t523 = cos(pkin(18)) / 0.2e1;
	t507 = sin(qJ(2));
	t509 = sin(pkin(19));
	t511 = cos(qJ(2));
	t513 = cos(pkin(19));
	t522 = pkin(1) * (t507 * t513 - t511 * t509);
	t521 = pkin(1) * (t507 * t509 + t511 * t513);
	t519 = pkin(1) ^ 2 - 0.2e1 * pkin(7) * t522;
	t518 = pkin(7) ^ 2 + t519;
	t520 = 0.1e1 / t518 / pkin(8);
	t512 = cos(qJ(1));
	t510 = sin(pkin(18));
	t508 = sin(qJ(1));
	t503 = -pkin(7) + t522;
	t501 = -pkin(3) ^ 2 + pkin(8) ^ 2 + t518;
	t500 = sqrt(-((pkin(7) - t525) * (pkin(7) + t525) + t519) * ((pkin(7) - t524) * (pkin(7) + t524) + t519));
	t499 = -t503 * t500 + t501 * t521;
	t498 = -t500 * t521 - t503 * t501;
	t497 = atan2((t499 * t523 + t498 * t510 / 0.2e1) * t520, (t498 * t523 - t510 * t499 / 0.2e1) * t520);
	t496 = cos(t497);
	t495 = sin(t497);
	t1 = [t512 * t496, -t512 * t495, t508, -t512 * pkin(15) + 0; t508 * t496, -t508 * t495, -t512, -t508 * pkin(15) + 0; t495, t496, 0, -pkin(17) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 7
	% From fkine_7_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:00:30
	% EndTime: 2020-11-07 14:00:30
	% DurationCPUTime: 0.10s
	% Computational Cost: add. (678->32), mult. (1017->35), div. (48->2), fcn. (671->13), ass. (0->25)
	t557 = -pkin(8) - pkin(3);
	t556 = -pkin(8) + pkin(3);
	t555 = sin(pkin(23)) / 0.2e1;
	t541 = sin(qJ(2));
	t543 = sin(pkin(19));
	t544 = cos(qJ(2));
	t546 = cos(pkin(19));
	t554 = pkin(7) * (t541 * t546 - t544 * t543);
	t553 = pkin(7) * (t541 * t543 + t544 * t546);
	t551 = (-0.2e1 * t554 + pkin(1)) * pkin(1);
	t550 = pkin(7) ^ 2 + t551;
	t552 = 0.1e1 / t550 / pkin(3);
	t545 = cos(qJ(1));
	t542 = sin(qJ(1));
	t540 = cos(pkin(23));
	t538 = -t541 * pkin(1) + pkin(16);
	t534 = pkin(1) - t554;
	t532 = pkin(3) ^ 2 - pkin(8) ^ 2 + t550;
	t531 = sqrt(-((pkin(7) - t557) * (pkin(7) + t557) + t551) * ((pkin(7) - t556) * (pkin(7) + t556) + t551));
	t530 = t534 * t531 + t532 * t553;
	t529 = -t531 * t553 + t534 * t532;
	t528 = qJ(2) + atan2((t540 * t530 / 0.2e1 + t529 * t555) * t552, (-t540 * t529 / 0.2e1 + t530 * t555) * t552);
	t527 = cos(t528);
	t526 = sin(t528);
	t1 = [-t545 * t526, -t545 * t527, t542, t545 * t538 + 0; -t542 * t526, -t542 * t527, -t545, t542 * t538 + 0; t527, -t526, 0, t544 * pkin(1) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 8
	% From fkine_8_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:00:30
	% EndTime: 2020-11-07 14:00:30
	% DurationCPUTime: 0.07s
	% Computational Cost: add. (339->28), mult. (498->28), div. (24->1), fcn. (332->11), ass. (0->20)
	t583 = -pkin(2) - pkin(13);
	t582 = -pkin(2) + pkin(13);
	t568 = sin(pkin(20));
	t569 = cos(pkin(20));
	t570 = sin(qJ(3));
	t572 = cos(qJ(3));
	t581 = pkin(6) * (-t572 * t568 - t570 * t569);
	t580 = pkin(6) * (t570 * t568 - t572 * t569);
	t579 = -0.2e1 * pkin(1) * t581 + pkin(6) ^ 2;
	t578 = pkin(1) ^ 2 + t579;
	t577 = 0.1e1 / t578 / pkin(2) / 0.2e1;
	t573 = cos(qJ(1));
	t571 = sin(qJ(1));
	t564 = -pkin(1) + t581;
	t562 = pkin(2) ^ 2 - pkin(13) ^ 2 + t578;
	t561 = sqrt(-((pkin(1) - t583) * (pkin(1) + t583) + t579) * ((pkin(1) - t582) * (pkin(1) + t582) + t579));
	t560 = qJ(2) + atan2((-t564 * t561 + t562 * t580) * t577, (-t561 * t580 - t564 * t562) * t577);
	t559 = cos(t560);
	t558 = sin(t560);
	t1 = [-t573 * t558, -t573 * t559, t571, t573 * pkin(16) + 0; -t571 * t558, -t571 * t559, -t573, t571 * pkin(16) + 0; t559, -t558, 0, pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 9
	% From fkine_9_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:00:30
	% EndTime: 2020-11-07 14:00:30
	% DurationCPUTime: 0.10s
	% Computational Cost: add. (629->30), mult. (909->33), div. (60->3), fcn. (584->14), ass. (0->29)
	t619 = -pkin(2) - pkin(13);
	t618 = -pkin(2) + pkin(13);
	t617 = 0.1e1 / pkin(2) / 0.2e1;
	t597 = sin(pkin(20));
	t598 = cos(pkin(20));
	t599 = sin(qJ(3));
	t601 = cos(qJ(3));
	t616 = pkin(6) * (-t601 * t597 - t599 * t598);
	t615 = pkin(6) * (t599 * t597 - t601 * t598);
	t612 = pkin(1) * t616;
	t594 = -0.2e1 * t612;
	t605 = pkin(6) ^ 2;
	t614 = t594 + t605;
	t590 = sqrt(-((pkin(1) - t619) * (pkin(1) + t619) + t614) * ((pkin(1) - t618) * (pkin(1) + t618) + t614));
	t606 = pkin(2) ^ 2;
	t613 = pkin(1) ^ 2 + t605;
	t611 = -pkin(13) ^ 2 + t613;
	t591 = t594 + t606 + t611;
	t593 = -pkin(1) + t616;
	t610 = 0.1e1 / (t594 + t613) * t617;
	t588 = qJ(2) + atan2((-t593 * t590 + t591 * t615) * t610, (-t590 * t615 - t593 * t591) * t610);
	t609 = 0.1e1 / pkin(13) * t617;
	t602 = cos(qJ(1));
	t600 = sin(qJ(1));
	t587 = -pkin(2) * sin(t588) + pkin(16);
	t586 = atan2(t590 * t609, (t606 - t611 + 0.2e1 * t612) * t609) + t588;
	t585 = cos(t586);
	t584 = sin(t586);
	t1 = [t602 * t584, t602 * t585, t600, t602 * t587 + 0; t600 * t584, t600 * t585, -t602, t600 * t587 + 0; -t585, t584, 0, pkin(2) * cos(t588) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 10
	% From fkine_10_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 14:00:30
	% EndTime: 2020-11-07 14:00:31
	% DurationCPUTime: 0.65s
	% Computational Cost: add. (9416->56), mult. (14112->66), div. (672->3), fcn. (8951->22), ass. (0->45)
	t680 = -pkin(8) - pkin(3);
	t679 = -pkin(8) + pkin(3);
	t678 = -pkin(9) - pkin(11);
	t677 = -pkin(9) + pkin(11);
	t650 = sin(qJ(2));
	t652 = sin(pkin(19));
	t654 = cos(qJ(2));
	t656 = cos(pkin(19));
	t670 = pkin(7) * (t650 * t656 - t654 * t652);
	t666 = (-0.2e1 * t670 + pkin(1)) * pkin(1);
	t637 = sqrt(-((pkin(7) - t680) * (pkin(7) + t680) + t666) * ((pkin(7) - t679) * (pkin(7) + t679) + t666));
	t664 = pkin(7) ^ 2 + t666;
	t638 = pkin(3) ^ 2 - pkin(8) ^ 2 + t664;
	t640 = pkin(1) - t670;
	t669 = pkin(7) * (t650 * t652 + t654 * t656);
	t635 = -t637 * t669 + t640 * t638;
	t676 = -t635 / 0.2e1;
	t636 = t640 * t637 + t638 * t669;
	t675 = t636 / 0.2e1;
	t674 = sin(pkin(23)) / 0.2e1;
	t673 = -cos(qJ(3)) / 0.2e1;
	t649 = sin(qJ(3));
	t668 = 0.1e1 / t664 / pkin(3);
	t633 = (t636 * t673 + t649 * t676) * t668;
	t634 = (t635 * t673 + t649 * t675) * t668;
	t646 = pkin(23) + pkin(22);
	t644 = sin(t646);
	t645 = cos(t646);
	t672 = pkin(5) * (t645 * t633 + t644 * t634);
	t671 = pkin(5) * (-t644 * t633 + t645 * t634);
	t667 = -0.2e1 * pkin(4) * t672 + pkin(5) ^ 2;
	t665 = pkin(4) ^ 2 + t667;
	t663 = 0.1e1 / t665 / pkin(9) / 0.2e1;
	t648 = cos(pkin(23));
	t631 = pkin(22) - atan2((t635 * t674 + t648 * t675) * t668, (t636 * t674 + t648 * t676) * t668) - qJ(2);
	t655 = cos(qJ(1));
	t651 = sin(qJ(1));
	t628 = pkin(4) * sin(t631) - t650 * pkin(1) + pkin(16);
	t626 = -pkin(4) + t672;
	t624 = pkin(9) ^ 2 - pkin(11) ^ 2 + t665;
	t623 = sqrt(-((pkin(4) - t678) * (pkin(4) + t678) + t667) * ((pkin(4) - t677) * (pkin(4) + t677) + t667));
	t622 = -atan2((-t626 * t623 + t624 * t671) * t663, (-t623 * t671 - t626 * t624) * t663) + t631;
	t621 = cos(t622);
	t620 = sin(t622);
	t1 = [-t655 * t620, t655 * t621, t651, t655 * t628 + 0; -t651 * t620, t651 * t621, -t655, t651 * t628 + 0; -t621, -t620, 0, pkin(4) * cos(t631) + t654 * pkin(1) + pkin(14) + 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end