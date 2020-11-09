% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% fivebar1DE2 (for one body)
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
% Datum: 2020-11-07 12:18
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = fivebar1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(2,1),uint8(0),zeros(5,1)}
assert(isreal(qJ) && all(size(qJ) == [2 1]), ...
  'fivebar1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [2x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'fivebar1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [5 1]), ...
  'fivebar1DE2_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [5x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:05:08
	% EndTime: 2020-11-07 12:05:08
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:05:08
	% EndTime: 2020-11-07 12:05:08
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (1->1), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t548 = cos(qJ(1));
	t547 = sin(qJ(1));
	t1 = [t548, -t547, 0, 0; t547, t548, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:05:08
	% EndTime: 2020-11-07 12:05:12
	% DurationCPUTime: 3.87s
	% Computational Cost: add. (13585->387), mult. (40338->457), div. (112->4), fcn. (4682->9), ass. (0->198)
	t807 = 4 * pkin(3);
	t670 = pkin(5) ^ 2;
	t621 = -t670 / 0.3e1;
	t673 = pkin(4) ^ 2;
	t806 = t621 - t673 / 0.3e1;
	t669 = t670 ^ 2;
	t672 = t673 ^ 2;
	t805 = -t669 / 0.6e1 + t672 / 0.6e1;
	t642 = cos(qJ(2));
	t607 = t642 ^ 2;
	t804 = -0.2e1 * t607;
	t677 = pkin(3) ^ 2;
	t675 = t677 ^ 2;
	t803 = 4 * t675;
	t802 = 2 * t677;
	t656 = 6 * t677;
	t681 = (pkin(2) ^ 2);
	t801 = 2 * t681;
	t683 = (pkin(1) ^ 2);
	t667 = 2 * t683;
	t688 = t681 ^ 2;
	t659 = 5 * t688;
	t800 = -pkin(4) - pkin(5);
	t799 = -pkin(4) + pkin(5);
	t641 = sin(qJ(1));
	t599 = pkin(2) * t641;
	t643 = cos(qJ(1));
	t798 = pkin(2) * t643;
	t640 = sin(qJ(2));
	t797 = pkin(3) * t640;
	t598 = pkin(3) * t642;
	t691 = pkin(3) * t677;
	t747 = t677 * t599;
	t796 = (-t640 * t691 + t747) * t607;
	t585 = pkin(1) - t798;
	t795 = t585 * t642;
	t666 = 3 * t683;
	t767 = t670 + t673;
	t589 = t666 - t767;
	t794 = t589 * t677;
	t601 = t677 + t683;
	t595 = t601 ^ 2;
	t726 = -t670 + t601;
	t793 = t595 * (-t673 + t726);
	t792 = t767 * t683;
	t610 = t643 ^ 2;
	t791 = t610 ^ 2 * t688;
	t687 = pkin(2) * t681;
	t790 = t643 * t610 * t687;
	t789 = t610 * t681;
	t788 = t640 * t641;
	t787 = t641 * t642;
	t786 = (pkin(1) - pkin(3)) * (pkin(1) + pkin(3));
	t785 = (pkin(1) + pkin(2)) * (pkin(1) - pkin(2));
	t784 = t675 * t607 ^ 2;
	t783 = t677 * t607;
	t782 = t683 * t670;
	t781 = t683 * t677;
	t606 = t642 * t607;
	t780 = t691 * t606;
	t624 = -0.3e1 / 0.2e1 * t670;
	t678 = t687 ^ 2;
	t682 = t683 ^ 2;
	t765 = t675 + t682;
	t777 = t669 / 0.2e1 - t672 / 0.2e1;
	t779 = t601 * ((t624 + t667) * t677 - 0.3e1 / 0.2e1 * t782 + t765 + t777) + t678;
	t628 = 0.2e1 / 0.3e1 * t673;
	t623 = -0.2e1 / 0.3e1 * t670;
	t731 = t623 + t601;
	t778 = t601 * (t628 + t731) + t688;
	t619 = -t670 / 0.6e1;
	t776 = t619 - t673 / 0.6e1;
	t633 = -0.2e1 / 0.3e1 * t673;
	t775 = t623 + t633;
	t774 = t624 + t666;
	t593 = -t677 / 0.3e1 + t683;
	t638 = t681 / 0.2e1;
	t773 = t638 + t683;
	t772 = 0.4e1 / 0.7e1 * t683 - t670 / 0.7e1;
	t650 = 10 * t677;
	t771 = t650 + t667;
	t603 = -3 * t677 + t683;
	t770 = t667 - t670;
	t769 = t669 - t672;
	t768 = -t670 + t673;
	t766 = t670 - t683;
	t764 = t677 - t683;
	t763 = -t681 + t683;
	t762 = t681 + t683;
	t761 = t682 - t675;
	t760 = t682 + t688;
	t759 = 0.4e1 * pkin(1);
	t758 = 0.2e1 * t797;
	t757 = 0.2e1 * t598;
	t756 = pkin(1) * t798;
	t755 = pkin(1) * t598;
	t754 = 0.8e1 * t790;
	t753 = 0.2e1 * t789;
	t752 = 0.8e1 * t784;
	t751 = -0.4e1 * t783;
	t750 = 0.4e1 * t783;
	t749 = pkin(1) * t780;
	t748 = pkin(2) * t788;
	t746 = t691 * t599;
	t745 = 0.12e2 * t783;
	t744 = 0.16e2 * t780;
	t743 = -t797 / 0.2e1;
	t721 = pkin(3) * t748;
	t580 = -0.2e1 * t721;
	t588 = -0.2e1 * t756;
	t727 = t677 + t762;
	t742 = 0.1e1 / (t585 * t757 + t580 + t588 + t727) / pkin(5) / pkin(4) ^ 2;
	t741 = t640 * t785;
	t587 = 0.2e1 * t755;
	t740 = 0.4e1 * t755;
	t739 = 0.6e1 * t755;
	t738 = 0.4e1 / 0.3e1 * t670 + 0.4e1 / 0.3e1 * t673 - (2 * t683);
	t665 = 4 * t683;
	t737 = 0.2e1 / 0.3e1 * t670 + t628 + t665;
	t629 = t673 / 0.3e1;
	t736 = t670 / 0.3e1 + t629 + t667;
	t735 = t683 + t776;
	t734 = t683 + t806;
	t622 = -t670 / 0.2e1;
	t733 = t622 - t673 / 0.2e1 + t683;
	t732 = t623 + t628 + t667;
	t657 = 3 * t677;
	t730 = t657 + t762;
	t729 = t666 + t768;
	t728 = t673 + t766;
	t725 = -t670 + t762;
	t568 = t588 + t753 + t763;
	t661 = -3 * t681;
	t710 = t677 + t725;
	t703 = -t673 + t710;
	t702 = t588 + t703;
	t558 = sqrt(t568 * t751 + 0.4e1 * t764 * t789 + 0.4e1 * t703 * t756 - t675 + (t661 + t728) * t802 - (t683 + (pkin(2) - t799) * (pkin(2) + t799)) * (t683 + (pkin(2) - t800) * (pkin(2) + t800)) + (-(t580 + t702) * t795 + t702 * t748) * t807);
	t566 = t770 * t677 + t765 - t782 - t805;
	t594 = t683 - t681 / 0.3e1;
	t569 = t594 * t580;
	t573 = t621 + t629 + t727;
	t574 = t585 + t598;
	t604 = t661 + t683;
	t722 = 0.8e1 * t749;
	t577 = t604 * t722;
	t579 = 0.10e2 * t794;
	t582 = t622 + t727;
	t583 = t673 + t726;
	t586 = pkin(1) + t598;
	t591 = (t665 + t670) * t677;
	t596 = 0.10e2 / 0.3e1 * t677;
	t597 = -0.30e2 * t670 + (60 * t683);
	t620 = -t670 / 0.4e1;
	t634 = 0.4e1 / 0.3e1 * t677;
	t635 = t677 / 0.3e1;
	t636 = t677 / 0.2e1;
	t648 = 15 * t675;
	t649 = 15 * t677;
	t651 = -0.2e1 * t670;
	t652 = -0.5e1 * t670;
	t653 = 7 * t675;
	t654 = 5 * t675;
	t655 = 7 * t677;
	t660 = 3 * t681;
	t663 = 3 * t682;
	t664 = 8 * t683;
	t684 = pkin(1) * t683;
	t700 = t566 + t688;
	t701 = -t721 + t773;
	t714 = -0.3e1 * t782 + t663 + t777;
	t717 = -0.6e1 * t721;
	t705 = ((t596 + t770) * t681 + t700) * t717 + (t648 + (-0.9e1 * t670 + (18 * t683)) * t677 + t714) * t681 + (t649 + t774) * t688 + t779;
	t716 = -0.4e1 * t721;
	t706 = t582 * t716;
	t707 = -(t660 + t601) * t797 + t730 * t599;
	t708 = -(t659 + ((5 * t677) + t589) * t801 + t601 * (t633 + t731)) * t797 + (t688 + (t771 + t775) * t681 + t654 + 0.2e1 * t794 + t683 * (t683 + t775)) * t599;
	t711 = t677 + t734;
	t712 = t638 + t735;
	t713 = -0.6e1 * t782 + (6 * t682) + t769;
	t715 = t573 * t716 + (t656 + t732) * t681 + t778;
	t718 = t606 * t746;
	t719 = t784 * t599;
	t720 = pkin(1) * t744;
	t723 = 0.20e2 / 0.3e1 * t677;
	t724 = ((-0.24e2 * (0.4e1 / 0.3e1 * t783 + t587 + t593) * t791 * t797 - 0.12e2 * (-0.8e1 / 0.3e1 * t719 + ((t634 + t712) * t599 - (0.4e1 / 0.3e1 * t681 + t636 + t735) * t797) * t750 + (-(t681 * t764) - 0.5e1 / 0.3e1 * t675 + t736 * t677 + t683 * t734) * t599 + (-t688 + (-t723 + t737) * t681 - (3 * t675) + t738 * t677 + t682) * t743 + (-t640 * t675 * t606 + ((t677 + t712) * t599 + (t801 - t764) * t743) * t598) * t759) * t789 + 0.24e2 * t594 * t719 + ((t660 + 0.3e1 / 0.2e1 * t677 + t733) * t599 + t604 * t797 / 0.2e1) * t720 - 0.6e1 * ((-(3 * t688) + (-t723 + t738) * t681 + t737 * t677 + t761) * t599 - 0.2e1 * (-0.5e1 / 0.3e1 * t688 + (-t677 + t736) * t681 + t683 * t711) * t797) * t783 - 0.6e1 * t708 * t755 - (t678 + ((21 * t677) + t589) * t688 + (t579 + t663 + (35 * t675) - 0.2e1 * t792) * t681 + t601 * (t653 + (t652 + t664 - 0.5e1 * t673) * t677 - t683 * t728)) * t599 + (0.7e1 * t678 + (t655 + t589) * t659 + (t579 + (21 * t675) + (9 * t682) - 0.6e1 * t792) * t681 + t793) * t797) * t558 + t574 * (0.16e2 * (t752 + t720 + (-8 * t675 + 12 * t781) * t607 + (-0.12e2 * pkin(1) * t691 + t684 * t807) * t642 - (6 * t781) + t765) * t791 + 0.24e2 * ((t683 - 0.2e1 / 0.3e1 * t681) * t752 + 0.14e2 * (-0.32e2 / 0.21e2 * (t683 + t681 / 0.4e1 + t677 / 0.4e1 - t670 / 0.8e1) * t721 + t688 / 0.7e1 + (0.16e2 / 0.21e2 * t677 + t772) * t681 + t675 / 0.7e1 + t772 * t677 + t682 - 0.3e1 / 0.7e1 * t782 + t669 / 0.42e2 - t672 / 0.42e2) * t783 + t593 * t706 - (t764 * t688) + (t591 - 0.10e2 / 0.3e1 * t675 + (2 * t682) - t782) * t681 + t566 * t786 + ((-0.2e1 / 0.3e1 * t721 + t683 + t636 + t620) * t744 + 0.6e1 * (-0.8e1 / 0.3e1 * (t620 + t635 + t773) * t721 + t688 / 0.3e1 + (0.4e1 / 0.3e1 * t683 + t634 + t621) * t681 + t682 + 0.2e1 / 0.3e1 * t781 - 0.2e1 / 0.3e1 * t782 - t675 / 0.3e1 + t669 / 0.18e2 - t672 / 0.18e2) * t598) * pkin(1)) * t789 + 0.16e2 * (-6 * t683 * t681 + t760) * t784 + 0.32e2 * (t580 * t785 + t582 * t604) * t749 + 0.24e2 * (t594 * t706 - t678 + (-t596 + t766) * t688 + (t591 + t761 + t805) * t681 + t683 * t566) * t783 + 0.8e1 * t705 * t755 - 0.8e1 * ((t655 + t774) * t688 + (t653 + (t652 + (10 * t683)) * t677 + t714) * t681 + t779) * t721 + (t688 ^ 2) + (t651 + t665 + (28 * t677)) * t678 + (t597 * t677 + (70 * t675) + t713) * t688 + (t597 * t675 + t713 * t656 + t769 * t667 - 0.6e1 * t682 * t670 + 0.4e1 * t684 ^ 2 + (28 * t691 ^ 2)) * t681 + t583 * t793) + (((0.4e1 * t796 + (t599 + t758) * t587 + t603 * t599 + (0.3e1 / 0.2e1 * t681 + t657 + t733) * t758) * t754 + 0.6e1 * ((0.2e1 * (t636 + t681 + t776) * t599 + pkin(3) * t741) * t751 + (-0.8e1 * t718 + 0.4e1 * ((t730 + t806) * t599 - (t660 + t711) * t797) * t598) * pkin(1) + t708) * t798) * t558 + t574 * (-0.32e2 * (t722 + (-0.4e1 * t640 * t746 + t803 + ((4 * t681) + t651 + t664) * t677) * t607 + (t620 - t677 + t701) * t740 + t580 * t786 + t582 * t603) * t790 - 0.8e1 * (t577 + (t582 * t785 + t569) * t745 + (t706 + (t656 + t770) * t681 + t700) * t739 + t705) * t798)) * t586) / ((-0.4e1 * (0.2e1 * t796 + (t802 + t681) * t797 + (-t764 + t587) * t599) * t789 + 0.8e1 * pkin(1) * t718 + ((pkin(2) * t803 + 0.8e1 * t677 * t687) * t641 + 0.4e1 * t691 * t741) * t607 - 0.4e1 * t707 * t755 - (t771 * t681 + t654 + t760 + 6 * t781) * t599 + (t659 + (t650 + 6 * t683) * t681 + t595) * t797) * t558 + t574 * (0.12e2 * (0.6e1 * (-0.4e1 / 0.9e1 * t721 + t683 + t681 / 0.3e1 + t635 + t673 / 0.9e1 - t670 / 0.9e1) * t783 + t593 * t580 + t573 * t786 + (t780 + (t673 / 0.6e1 + t619 + t701) * t598) * t759) * t789 + t577 + (t573 * t785 + t569) * t745 + t715 * t739 + ((t596 + t732) * t681 + t778) * t717 + t678 + (t649 + t729) * t688 + (t729 * t656 + t768 * t667 + t648 + t663) * t681 + t595 * t583) + ((t754 * t797 + 0.4e1 * (t747 * t804 + (t599 - t797) * t587 + t707) * t798) * t558 + t574 * (-0.8e1 * (t587 + t750 + t603) * t790 - 0.6e1 * (t763 * t750 + (t580 + t573) * t740 + t715) * t798)) * t586) / 0.4e1;
	t709 = -pkin(3) + t748;
	t704 = t657 + t673 + t725;
	t572 = t642 * t643 + t788;
	t571 = t640 * t643 - t787;
	t567 = t588 + t673 + t710;
	t557 = (-t709 + t795) * t558 + (t567 * t585 + t568 * t757) * t640 + (t567 * t642 + (0.4e1 * t607 - 0.2e1) * t585 * pkin(3)) * t599;
	t556 = (pkin(2) * t787 + t585 * t640) * t558 - (t588 + t704 + t716) * t795 + t709 * t588 + t704 * t748 + (t568 * t804 - t583 - t660 + t753) * pkin(3);
	t553 = (t556 * t558 / 0.4e1 + t557 * t724) * t742;
	t552 = (t556 * t724 - t557 * t558 / 0.4e1) * t742;
	t551 = qJ(1) + atan2(t552 * t571 + t553 * t572, t552 * t572 - t553 * t571);
	t550 = cos(t551);
	t549 = sin(t551);
	t1 = [-t550, t549, 0, 0 + t798; -t549, -t550, 0, t599 + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:05:12
	% EndTime: 2020-11-07 12:05:12
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t809 = cos(qJ(2));
	t808 = sin(qJ(2));
	t1 = [t809, -t808, 0, pkin(1) + 0; t808, t809, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 12:05:12
	% EndTime: 2020-11-07 12:05:12
	% DurationCPUTime: 0.20s
	% Computational Cost: add. (580->57), mult. (1210->60), div. (16->2), fcn. (306->9), ass. (0->41)
	t855 = -pkin(4) - pkin(5);
	t854 = -pkin(4) + pkin(5);
	t853 = pkin(2) * sin(qJ(1));
	t825 = cos(qJ(1));
	t852 = pkin(2) * t825;
	t824 = cos(qJ(2));
	t851 = pkin(3) * t824;
	t845 = pkin(1) * t852;
	t819 = -0.2e1 * t845;
	t831 = pkin(2) ^ 2;
	t832 = pkin(1) ^ 2;
	t848 = t831 * t825 ^ 2;
	t844 = 0.2e1 * t848;
	t816 = t819 - t831 + t832 + t844;
	t820 = t824 ^ 2;
	t850 = t816 * t820;
	t818 = pkin(1) - t852;
	t849 = t818 * t824;
	t847 = t831 + t832;
	t846 = 0.2e1 * t851;
	t822 = sin(qJ(2));
	t843 = t822 * t853;
	t827 = pkin(5) ^ 2;
	t842 = t827 - 0.3e1 * t831 - t832;
	t841 = -t827 + t847;
	t839 = pkin(3) * t843;
	t817 = -0.2e1 * t839;
	t830 = pkin(3) ^ 2;
	t840 = 0.1e1 / (t818 * t846 + t817 + t819 + t830 + t847) / pkin(4) / 0.2e1;
	t838 = t830 + t841;
	t837 = -pkin(3) + t843;
	t828 = pkin(4) ^ 2;
	t836 = 0.3e1 * t830 + t828 + t841;
	t835 = -t828 + t838;
	t834 = t819 + t835;
	t815 = t819 + t828 + t838;
	t813 = sqrt(-0.4e1 * t830 * t850 + 0.4e1 * (t830 - t832) * t848 + 0.4e1 * t835 * t845 - t830 ^ 2 + 0.2e1 * (t828 + t842) * t830 - (t832 + (pkin(2) - t854) * (pkin(2) + t854)) * (t832 + (pkin(2) - t855) * (pkin(2) + t855)) + 0.4e1 * (-(t817 + t834) * t849 + t834 * t843) * pkin(3));
	t812 = qJ(2) + atan2(((-t837 + t849) * t813 + (t818 * t815 + t816 * t846) * t822 + (t815 * t824 + (0.4e1 * t820 - 0.2e1) * t818 * pkin(3)) * t853) * t840, ((t822 * t818 + t824 * t853) * t813 - (t819 + t836 - 0.4e1 * t839) * t849 + t837 * t819 + t836 * t843 + (-0.2e1 * t850 + t844 - t828 - t830 + t842) * pkin(3)) * t840);
	t811 = cos(t812);
	t810 = sin(t812);
	t1 = [t811, -t810, 0, pkin(1) + 0 + t851; t810, t811, 0, pkin(3) * t822 + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end