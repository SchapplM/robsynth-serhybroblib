% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% fivebar1DE1 (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [2x1]
%   Generalized joint coordinates (joint angles)
% link_index [1x1 uint8]
%   index of the body frame to be returned (0=base).
% pkin [5x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[AB,AE,BC,CD,ED]';
% 
% Output:
% Tc_mdh [4x4]
%   homogenous transformation matrices for the body frame of "link_index"

% Quelle: HybrDyn-Toolbox
% Datum: 2020-11-06 21:24
% Revision: 185df2487f6f464608cf95cf4d8edf6fc91a13d8 (2020-11-05)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = fivebar1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(2,1),uint8(0),zeros(5,1)}
assert(isreal(qJ) && all(size(qJ) == [2 1]), ...
  'fivebar1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [2x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'fivebar1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [5 1]), ...
  'fivebar1DE1_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [5x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 21:02:39
	% EndTime: 2020-11-06 21:02:39
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 21:02:39
	% EndTime: 2020-11-06 21:02:39
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (1->1), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t554 = cos(qJ(1));
	t553 = sin(qJ(1));
	t1 = [t554, -t553, 0, 0; t553, t554, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 21:02:39
	% EndTime: 2020-11-06 21:02:43
	% DurationCPUTime: 4.41s
	% Computational Cost: add. (27158->386), mult. (80682->461), div. (224->4), fcn. (9370->9), ass. (0->200)
	t815 = 4 * pkin(3);
	t678 = pkin(5) ^ 2;
	t629 = -t678 / 0.3e1;
	t681 = pkin(4) ^ 2;
	t814 = t629 - t681 / 0.3e1;
	t677 = t678 ^ 2;
	t680 = t681 ^ 2;
	t813 = -t677 / 0.6e1 + t680 / 0.6e1;
	t650 = cos(qJ(2));
	t615 = t650 ^ 2;
	t812 = -0.2e1 * t615;
	t685 = pkin(3) ^ 2;
	t683 = t685 ^ 2;
	t811 = 4 * t683;
	t810 = 2 * t685;
	t664 = 6 * t685;
	t689 = (pkin(2) ^ 2);
	t809 = 2 * t689;
	t691 = (pkin(1) ^ 2);
	t675 = 2 * t691;
	t696 = t689 ^ 2;
	t667 = 5 * t696;
	t808 = -pkin(4) - pkin(5);
	t807 = -pkin(4) + pkin(5);
	t649 = sin(qJ(1));
	t607 = pkin(2) * t649;
	t651 = cos(qJ(1));
	t806 = pkin(2) * t651;
	t606 = pkin(3) * t650;
	t648 = sin(qJ(2));
	t805 = t648 * pkin(3);
	t699 = pkin(3) * t685;
	t754 = t685 * t607;
	t804 = (-t648 * t699 + t754) * t615;
	t593 = pkin(1) - t806;
	t803 = t593 * t650;
	t674 = 3 * t691;
	t775 = t678 + t681;
	t597 = t674 - t775;
	t802 = t597 * t685;
	t609 = t685 + t691;
	t603 = t609 ^ 2;
	t734 = -t678 + t609;
	t801 = t603 * (-t681 + t734);
	t800 = t775 * t691;
	t618 = t651 ^ 2;
	t799 = t618 ^ 2 * t696;
	t695 = pkin(2) * t689;
	t798 = t651 * t618 * t695;
	t797 = t618 * t689;
	t796 = t648 * t649;
	t795 = t649 * t650;
	t794 = (pkin(1) - pkin(3)) * (pkin(1) + pkin(3));
	t793 = (pkin(1) + pkin(2)) * (pkin(1) - pkin(2));
	t792 = t683 * t615 ^ 2;
	t791 = t685 * t615;
	t790 = t691 * t678;
	t789 = t691 * t685;
	t614 = t650 * t615;
	t788 = t699 * t614;
	t632 = -0.3e1 / 0.2e1 * t678;
	t686 = t695 ^ 2;
	t690 = t691 ^ 2;
	t773 = t683 + t690;
	t785 = t677 / 0.2e1 - t680 / 0.2e1;
	t787 = t609 * ((t632 + t675) * t685 - 0.3e1 / 0.2e1 * t790 + t773 + t785) + t686;
	t636 = 0.2e1 / 0.3e1 * t681;
	t631 = -0.2e1 / 0.3e1 * t678;
	t739 = t631 + t609;
	t786 = t609 * (t636 + t739) + t696;
	t627 = -t678 / 0.6e1;
	t784 = t627 - t681 / 0.6e1;
	t641 = -0.2e1 / 0.3e1 * t681;
	t783 = t631 + t641;
	t782 = t632 + t674;
	t601 = -t685 / 0.3e1 + t691;
	t646 = t689 / 0.2e1;
	t781 = t646 + t691;
	t780 = 0.4e1 / 0.7e1 * t691 - t678 / 0.7e1;
	t658 = 10 * t685;
	t779 = t658 + t675;
	t611 = -3 * t685 + t691;
	t778 = t675 - t678;
	t777 = t677 - t680;
	t776 = -t678 + t681;
	t774 = t678 - t691;
	t772 = t685 - t691;
	t771 = -t689 + t691;
	t770 = t689 + t691;
	t769 = t690 - t683;
	t768 = t690 + t696;
	t767 = 0.4e1 * pkin(1);
	t766 = 0.2e1 * t606;
	t765 = 0.2e1 * t805;
	t764 = pkin(1) * t806;
	t763 = pkin(1) * t606;
	t762 = 0.8e1 * t798;
	t761 = 0.2e1 * t797;
	t760 = 0.8e1 * t792;
	t759 = -0.4e1 * t791;
	t758 = 0.4e1 * t791;
	t757 = pkin(1) * t788;
	t756 = pkin(2) * t796;
	t755 = t699 * t607;
	t753 = 0.12e2 * t791;
	t752 = 0.16e2 * t788;
	t751 = -t805 / 0.2e1;
	t729 = pkin(3) * t756;
	t588 = -0.2e1 * t729;
	t596 = -0.2e1 * t764;
	t735 = t685 + t770;
	t750 = 0.1e1 / (t593 * t766 + t588 + t596 + t735) / pkin(5) / pkin(4) ^ 2;
	t749 = t648 * t793;
	t595 = 0.2e1 * t763;
	t748 = 0.4e1 * t763;
	t747 = 0.6e1 * t763;
	t746 = 0.4e1 / 0.3e1 * t678 + 0.4e1 / 0.3e1 * t681 - (2 * t691);
	t673 = 4 * t691;
	t745 = 0.2e1 / 0.3e1 * t678 + t636 + t673;
	t637 = t681 / 0.3e1;
	t744 = t678 / 0.3e1 + t637 + t675;
	t743 = t691 + t784;
	t742 = t691 + t814;
	t630 = -t678 / 0.2e1;
	t741 = t630 - t681 / 0.2e1 + t691;
	t740 = t631 + t636 + t675;
	t665 = 3 * t685;
	t738 = t665 + t770;
	t737 = t674 + t776;
	t736 = t681 + t774;
	t733 = -t678 + t770;
	t576 = t596 + t761 + t771;
	t669 = -3 * t689;
	t718 = t685 + t733;
	t711 = -t681 + t718;
	t710 = t596 + t711;
	t566 = sqrt(t576 * t759 + 0.4e1 * t772 * t797 + 0.4e1 * t711 * t764 - t683 + (t669 + t736) * t810 - (t691 + (pkin(2) - t807) * (pkin(2) + t807)) * (t691 + (pkin(2) - t808) * (pkin(2) + t808)) + (-(t588 + t710) * t803 + t710 * t756) * t815);
	t574 = t778 * t685 + t773 - t790 - t813;
	t602 = t691 - t689 / 0.3e1;
	t577 = t602 * t588;
	t581 = t629 + t637 + t735;
	t582 = t593 + t606;
	t612 = t669 + t691;
	t730 = 0.8e1 * t757;
	t585 = t612 * t730;
	t587 = 0.10e2 * t802;
	t590 = t630 + t735;
	t591 = t681 + t734;
	t594 = pkin(1) + t606;
	t599 = (t673 + t678) * t685;
	t604 = 0.10e2 / 0.3e1 * t685;
	t605 = -0.30e2 * t678 + (60 * t691);
	t628 = -t678 / 0.4e1;
	t642 = 0.4e1 / 0.3e1 * t685;
	t643 = t685 / 0.3e1;
	t644 = t685 / 0.2e1;
	t656 = 15 * t683;
	t657 = 15 * t685;
	t659 = -0.2e1 * t678;
	t660 = -0.5e1 * t678;
	t661 = 7 * t683;
	t662 = 5 * t683;
	t663 = 7 * t685;
	t668 = 3 * t689;
	t671 = 3 * t690;
	t672 = 8 * t691;
	t692 = pkin(1) * t691;
	t708 = t574 + t696;
	t709 = -t729 + t781;
	t722 = -0.3e1 * t790 + t671 + t785;
	t725 = -0.6e1 * t729;
	t713 = ((t604 + t778) * t689 + t708) * t725 + (t656 + (-0.9e1 * t678 + (18 * t691)) * t685 + t722) * t689 + (t657 + t782) * t696 + t787;
	t724 = -0.4e1 * t729;
	t714 = t590 * t724;
	t715 = -(t668 + t609) * t805 + t738 * t607;
	t716 = -(t667 + ((5 * t685) + t597) * t809 + t609 * (t641 + t739)) * t805 + (t696 + (t779 + t783) * t689 + t662 + 0.2e1 * t802 + t691 * (t691 + t783)) * t607;
	t719 = t685 + t742;
	t720 = t646 + t743;
	t721 = -0.6e1 * t790 + (6 * t690) + t777;
	t723 = t581 * t724 + (t664 + t740) * t689 + t786;
	t726 = t614 * t755;
	t727 = t792 * t607;
	t728 = pkin(1) * t752;
	t731 = 0.20e2 / 0.3e1 * t685;
	t732 = ((-0.24e2 * (0.4e1 / 0.3e1 * t791 + t595 + t601) * t799 * t805 - 0.12e2 * (-0.8e1 / 0.3e1 * t727 + ((t642 + t720) * t607 - (0.4e1 / 0.3e1 * t689 + t644 + t743) * t805) * t758 + (-(t689 * t772) - 0.5e1 / 0.3e1 * t683 + t744 * t685 + t691 * t742) * t607 + (-t696 + (-t731 + t745) * t689 - (3 * t683) + t746 * t685 + t690) * t751 + (-t648 * t683 * t614 + ((t685 + t720) * t607 + (t809 - t772) * t751) * t606) * t767) * t797 + 0.24e2 * t602 * t727 + ((t668 + 0.3e1 / 0.2e1 * t685 + t741) * t607 + t612 * t805 / 0.2e1) * t728 - 0.6e1 * ((-(3 * t696) + (-t731 + t746) * t689 + t745 * t685 + t769) * t607 - 0.2e1 * (-0.5e1 / 0.3e1 * t696 + (-t685 + t744) * t689 + t691 * t719) * t805) * t791 - 0.6e1 * t716 * t763 - (t686 + ((21 * t685) + t597) * t696 + (t587 + t671 + (35 * t683) - 0.2e1 * t800) * t689 + t609 * (t661 + (t660 + t672 - 0.5e1 * t681) * t685 - t691 * t736)) * t607 + (0.7e1 * t686 + (t663 + t597) * t667 + (t587 + (21 * t683) + (9 * t690) - 0.6e1 * t800) * t689 + t801) * t805) * t566 + t582 * (0.16e2 * (t760 + t728 + (-8 * t683 + 12 * t789) * t615 + (-0.12e2 * pkin(1) * t699 + t692 * t815) * t650 - (6 * t789) + t773) * t799 + 0.24e2 * ((t691 - 0.2e1 / 0.3e1 * t689) * t760 + 0.14e2 * (-0.32e2 / 0.21e2 * (t691 + t689 / 0.4e1 + t685 / 0.4e1 - t678 / 0.8e1) * t729 + t696 / 0.7e1 + (0.16e2 / 0.21e2 * t685 + t780) * t689 + t683 / 0.7e1 + t780 * t685 + t690 - 0.3e1 / 0.7e1 * t790 + t677 / 0.42e2 - t680 / 0.42e2) * t791 + t601 * t714 - (t772 * t696) + (t599 - 0.10e2 / 0.3e1 * t683 + (2 * t690) - t790) * t689 + t574 * t794 + ((-0.2e1 / 0.3e1 * t729 + t691 + t644 + t628) * t752 + 0.6e1 * (-0.8e1 / 0.3e1 * (t628 + t643 + t781) * t729 + t696 / 0.3e1 + (0.4e1 / 0.3e1 * t691 + t642 + t629) * t689 + t690 + 0.2e1 / 0.3e1 * t789 - 0.2e1 / 0.3e1 * t790 - t683 / 0.3e1 + t677 / 0.18e2 - t680 / 0.18e2) * t606) * pkin(1)) * t797 + 0.16e2 * (-6 * t691 * t689 + t768) * t792 + 0.32e2 * (t588 * t793 + t590 * t612) * t757 + 0.24e2 * (t602 * t714 - t686 + (-t604 + t774) * t696 + (t599 + t769 + t813) * t689 + t691 * t574) * t791 + 0.8e1 * t713 * t763 - 0.8e1 * ((t663 + t782) * t696 + (t661 + (t660 + (10 * t691)) * t685 + t722) * t689 + t787) * t729 + (t696 ^ 2) + (t659 + t673 + (28 * t685)) * t686 + (t605 * t685 + (70 * t683) + t721) * t696 + (t605 * t683 + t721 * t664 + t777 * t675 - 0.6e1 * t690 * t678 + 0.4e1 * t692 ^ 2 + (28 * t699 ^ 2)) * t689 + t591 * t801) + (((0.4e1 * t804 + (t607 + t765) * t595 + t611 * t607 + (0.3e1 / 0.2e1 * t689 + t665 + t741) * t765) * t762 + 0.6e1 * ((0.2e1 * (t644 + t689 + t784) * t607 + pkin(3) * t749) * t759 + (-0.8e1 * t726 + 0.4e1 * ((t738 + t814) * t607 - (t668 + t719) * t805) * t606) * pkin(1) + t716) * t806) * t566 + t582 * (-0.32e2 * (t730 + (-0.4e1 * t648 * t755 + t811 + ((4 * t689) + t659 + t672) * t685) * t615 + (t628 - t685 + t709) * t748 + t588 * t794 + t590 * t611) * t798 - 0.8e1 * (t585 + (t590 * t793 + t577) * t753 + (t714 + (t664 + t778) * t689 + t708) * t747 + t713) * t806)) * t594) / ((-0.4e1 * (0.2e1 * t804 + (t810 + t689) * t805 + (-t772 + t595) * t607) * t797 + 0.8e1 * pkin(1) * t726 + ((pkin(2) * t811 + 0.8e1 * t685 * t695) * t649 + 0.4e1 * t699 * t749) * t615 - 0.4e1 * t715 * t763 - (t779 * t689 + t662 + t768 + 6 * t789) * t607 + (t667 + (t658 + 6 * t691) * t689 + t603) * t805) * t566 + t582 * (0.12e2 * (0.6e1 * (-0.4e1 / 0.9e1 * t729 + t691 + t689 / 0.3e1 + t643 + t681 / 0.9e1 - t678 / 0.9e1) * t791 + t601 * t588 + t581 * t794 + (t788 + (t681 / 0.6e1 + t627 + t709) * t606) * t767) * t797 + t585 + (t581 * t793 + t577) * t753 + t723 * t747 + ((t604 + t740) * t689 + t786) * t725 + t686 + (t657 + t737) * t696 + (t737 * t664 + t776 * t675 + t656 + t671) * t689 + t603 * t591) + ((t762 * t805 + 0.4e1 * (t754 * t812 + (t607 - t805) * t595 + t715) * t806) * t566 + t582 * (-0.8e1 * (t595 + t758 + t611) * t798 - 0.6e1 * (t771 * t758 + (t588 + t581) * t748 + t723) * t806)) * t594) / 0.4e1;
	t717 = -pkin(3) + t756;
	t712 = t665 + t681 + t733;
	t580 = t650 * t651 + t796;
	t579 = t648 * t651 - t795;
	t575 = t596 + t681 + t718;
	t565 = (-t717 + t803) * t566 + (t575 * t593 + t576 * t766) * t648 + (t575 * t650 + (0.4e1 * t615 - 0.2e1) * t593 * pkin(3)) * t607;
	t564 = (pkin(2) * t795 + t593 * t648) * t566 - (t596 + t712 + t724) * t803 + t717 * t596 + t712 * t756 + (t576 * t812 - t591 - t668 + t761) * pkin(3);
	t561 = (t564 * t566 / 0.4e1 + t565 * t732) * t750;
	t560 = (t564 * t732 - t565 * t566 / 0.4e1) * t750;
	t559 = atan2(t560 * t579 + t561 * t580, t560 * t580 - t561 * t579);
	t558 = cos(t559);
	t557 = sin(t559);
	t556 = t557 * t649 - t558 * t651;
	t555 = -t557 * t651 - t558 * t649;
	t1 = [t556, -t555, 0, 0 + t806; t555, t556, 0, t607 + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 21:02:43
	% EndTime: 2020-11-06 21:02:43
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t817 = cos(qJ(2));
	t816 = sin(qJ(2));
	t1 = [t817, -t816, 0, pkin(1) + 0; t816, t817, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 21:02:43
	% EndTime: 2020-11-06 21:02:43
	% DurationCPUTime: 0.22s
	% Computational Cost: add. (1151->58), mult. (2426->64), div. (32->2), fcn. (618->9), ass. (0->43)
	t865 = -pkin(4) - pkin(5);
	t864 = -pkin(4) + pkin(5);
	t863 = pkin(2) * sin(qJ(1));
	t835 = cos(qJ(1));
	t862 = pkin(2) * t835;
	t834 = cos(qJ(2));
	t861 = pkin(3) * t834;
	t855 = pkin(1) * t862;
	t829 = -0.2e1 * t855;
	t841 = pkin(2) ^ 2;
	t842 = pkin(1) ^ 2;
	t858 = t841 * t835 ^ 2;
	t854 = 0.2e1 * t858;
	t826 = t829 - t841 + t842 + t854;
	t830 = t834 ^ 2;
	t860 = t826 * t830;
	t828 = pkin(1) - t862;
	t859 = t828 * t834;
	t857 = t841 + t842;
	t856 = 0.2e1 * t861;
	t832 = sin(qJ(2));
	t853 = t832 * t863;
	t837 = pkin(5) ^ 2;
	t852 = t837 - 0.3e1 * t841 - t842;
	t851 = -t837 + t857;
	t849 = pkin(3) * t853;
	t827 = -0.2e1 * t849;
	t840 = pkin(3) ^ 2;
	t850 = 0.1e1 / (t828 * t856 + t827 + t829 + t840 + t857) / pkin(4) / 0.2e1;
	t848 = t840 + t851;
	t847 = -pkin(3) + t853;
	t838 = pkin(4) ^ 2;
	t846 = 0.3e1 * t840 + t838 + t851;
	t845 = -t838 + t848;
	t844 = t829 + t845;
	t825 = t829 + t838 + t848;
	t823 = sqrt(-0.4e1 * t840 * t860 + 0.4e1 * (t840 - t842) * t858 + 0.4e1 * t845 * t855 - t840 ^ 2 + 0.2e1 * (t838 + t852) * t840 - (t842 + (pkin(2) - t864) * (pkin(2) + t864)) * (t842 + (pkin(2) - t865) * (pkin(2) + t865)) + 0.4e1 * (-(t827 + t844) * t859 + t844 * t853) * pkin(3));
	t822 = atan2(((-t847 + t859) * t823 + (t825 * t828 + t826 * t856) * t832 + (t825 * t834 + (0.4e1 * t830 - 0.2e1) * t828 * pkin(3)) * t863) * t850, ((t828 * t832 + t834 * t863) * t823 - (t829 + t846 - 0.4e1 * t849) * t859 + t847 * t829 + t846 * t853 + (-0.2e1 * t860 + t854 - t838 - t840 + t852) * pkin(3)) * t850);
	t821 = cos(t822);
	t820 = sin(t822);
	t819 = -t820 * t832 + t821 * t834;
	t818 = t820 * t834 + t821 * t832;
	t1 = [t819, -t818, 0, pkin(1) + 0 + t861; t818, t819, 0, pkin(3) * t832 + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end