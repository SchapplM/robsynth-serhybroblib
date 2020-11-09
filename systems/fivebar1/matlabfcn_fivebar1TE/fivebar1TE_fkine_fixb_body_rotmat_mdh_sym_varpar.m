% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% fivebar1TE (for one body)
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
% Datum: 2020-11-06 19:08
% Revision: 185df2487f6f464608cf95cf4d8edf6fc91a13d8 (2020-11-05)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = fivebar1TE_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(2,1),uint8(0),zeros(5,1)}
assert(isreal(qJ) && all(size(qJ) == [2 1]), ...
  'fivebar1TE_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [2x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'fivebar1TE_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [5 1]), ...
  'fivebar1TE_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [5x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 18:58:33
	% EndTime: 2020-11-06 18:58:33
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 18:58:33
	% EndTime: 2020-11-06 18:58:33
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (1->1), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t550 = cos(qJ(1));
	t549 = sin(qJ(1));
	t1 = [t550, -t549, 0, 0; t549, t550, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 18:58:33
	% EndTime: 2020-11-06 18:58:37
	% DurationCPUTime: 3.72s
	% Computational Cost: add. (13582->386), mult. (40346->461), div. (112->4), fcn. (4682->6), ass. (0->199)
	t811 = 4 * pkin(3);
	t672 = pkin(5) ^ 2;
	t623 = -t672 / 0.3e1;
	t675 = pkin(4) ^ 2;
	t810 = t623 - t675 / 0.3e1;
	t671 = t672 ^ 2;
	t674 = t675 ^ 2;
	t809 = -t671 / 0.6e1 + t674 / 0.6e1;
	t644 = cos(qJ(2));
	t609 = t644 ^ 2;
	t808 = -0.2e1 * t609;
	t679 = pkin(3) ^ 2;
	t677 = t679 ^ 2;
	t807 = 4 * t677;
	t806 = 2 * t679;
	t658 = 6 * t679;
	t683 = (pkin(2) ^ 2);
	t805 = 2 * t683;
	t685 = (pkin(1) ^ 2);
	t669 = 2 * t685;
	t690 = t683 ^ 2;
	t661 = 5 * t690;
	t804 = -pkin(4) - pkin(5);
	t803 = -pkin(4) + pkin(5);
	t643 = sin(qJ(1));
	t601 = pkin(2) * t643;
	t645 = cos(qJ(1));
	t802 = pkin(2) * t645;
	t642 = sin(qJ(2));
	t801 = pkin(3) * t642;
	t600 = pkin(3) * t644;
	t693 = pkin(3) * t679;
	t751 = t679 * t601;
	t800 = (-t642 * t693 + t751) * t609;
	t587 = pkin(1) - t802;
	t799 = t587 * t644;
	t668 = 3 * t685;
	t771 = t672 + t675;
	t591 = t668 - t771;
	t798 = t591 * t679;
	t603 = t679 + t685;
	t597 = t603 ^ 2;
	t730 = -t672 + t603;
	t797 = t597 * (-t675 + t730);
	t796 = t771 * t685;
	t612 = t645 ^ 2;
	t795 = t612 ^ 2 * t690;
	t689 = pkin(2) * t683;
	t794 = t645 * t612 * t689;
	t793 = t642 * t643;
	t792 = t643 * t644;
	t791 = (pkin(1) - pkin(3)) * (pkin(1) + pkin(3));
	t790 = (pkin(1) + pkin(2)) * (pkin(1) - pkin(2));
	t789 = t677 * t609 ^ 2;
	t788 = t679 * t609;
	t787 = t683 * t612;
	t786 = t685 * t672;
	t785 = t685 * t679;
	t608 = t644 * t609;
	t784 = t693 * t608;
	t626 = -0.3e1 / 0.2e1 * t672;
	t680 = t689 ^ 2;
	t684 = t685 ^ 2;
	t769 = t677 + t684;
	t781 = t671 / 0.2e1 - t674 / 0.2e1;
	t783 = t603 * ((t626 + t669) * t679 - 0.3e1 / 0.2e1 * t786 + t769 + t781) + t680;
	t630 = 0.2e1 / 0.3e1 * t675;
	t625 = -0.2e1 / 0.3e1 * t672;
	t735 = t625 + t603;
	t782 = t603 * (t630 + t735) + t690;
	t621 = -t672 / 0.6e1;
	t780 = t621 - t675 / 0.6e1;
	t635 = -0.2e1 / 0.3e1 * t675;
	t779 = t625 + t635;
	t778 = t626 + t668;
	t595 = -t679 / 0.3e1 + t685;
	t640 = t683 / 0.2e1;
	t777 = t640 + t685;
	t776 = 0.4e1 / 0.7e1 * t685 - t672 / 0.7e1;
	t652 = 10 * t679;
	t775 = t652 + t669;
	t605 = -3 * t679 + t685;
	t774 = t669 - t672;
	t773 = t671 - t674;
	t772 = -t672 + t675;
	t770 = t672 - t685;
	t768 = t679 - t685;
	t767 = -t683 + t685;
	t766 = t683 + t685;
	t765 = t684 - t677;
	t764 = t684 + t690;
	t763 = 0.4e1 * pkin(1);
	t762 = 0.2e1 * t801;
	t761 = 0.2e1 * t600;
	t760 = pkin(1) * t802;
	t759 = pkin(1) * t600;
	t758 = 0.8e1 * t794;
	t757 = 0.8e1 * t789;
	t756 = -0.4e1 * t788;
	t755 = 0.4e1 * t788;
	t754 = 0.2e1 * t787;
	t753 = pkin(1) * t784;
	t752 = pkin(2) * t793;
	t750 = t693 * t601;
	t749 = 0.12e2 * t788;
	t748 = 0.16e2 * t784;
	t747 = -t801 / 0.2e1;
	t725 = pkin(3) * t752;
	t582 = -0.2e1 * t725;
	t590 = -0.2e1 * t760;
	t731 = t679 + t766;
	t746 = 0.1e1 / (t587 * t761 + t582 + t590 + t731) / pkin(5) / pkin(4) ^ 2;
	t745 = t642 * t790;
	t589 = 0.2e1 * t759;
	t744 = 0.4e1 * t759;
	t743 = 0.6e1 * t759;
	t742 = 0.4e1 / 0.3e1 * t672 + 0.4e1 / 0.3e1 * t675 - (2 * t685);
	t667 = 4 * t685;
	t741 = 0.2e1 / 0.3e1 * t672 + t630 + t667;
	t631 = t675 / 0.3e1;
	t740 = t672 / 0.3e1 + t631 + t669;
	t739 = t685 + t780;
	t738 = t685 + t810;
	t624 = -t672 / 0.2e1;
	t737 = t624 - t675 / 0.2e1 + t685;
	t736 = t625 + t630 + t669;
	t659 = 3 * t679;
	t734 = t659 + t766;
	t733 = t668 + t772;
	t732 = t675 + t770;
	t729 = -t672 + t766;
	t570 = t590 + t754 + t767;
	t663 = -3 * t683;
	t713 = t679 + t729;
	t706 = -t675 + t713;
	t704 = t590 + t706;
	t560 = sqrt(t570 * t756 + 0.4e1 * t768 * t787 + 0.4e1 * t706 * t760 - t677 + (t663 + t732) * t806 - (t685 + (pkin(2) - t803) * (pkin(2) + t803)) * (t685 + (pkin(2) - t804) * (pkin(2) + t804)) + (-(t582 + t704) * t799 + t704 * t752) * t811);
	t568 = t774 * t679 + t769 - t786 - t809;
	t596 = t685 - t683 / 0.3e1;
	t571 = t596 * t582;
	t575 = t623 + t631 + t731;
	t576 = t587 + t600;
	t606 = t663 + t685;
	t726 = 0.8e1 * t753;
	t579 = t606 * t726;
	t581 = 0.10e2 * t798;
	t584 = t624 + t731;
	t585 = t675 + t730;
	t588 = pkin(1) + t600;
	t593 = (t667 + t672) * t679;
	t598 = 0.10e2 / 0.3e1 * t679;
	t599 = -0.30e2 * t672 + (60 * t685);
	t622 = -t672 / 0.4e1;
	t636 = 0.4e1 / 0.3e1 * t679;
	t637 = t679 / 0.3e1;
	t638 = t679 / 0.2e1;
	t650 = 15 * t677;
	t651 = 15 * t679;
	t653 = -0.2e1 * t672;
	t654 = -0.5e1 * t672;
	t655 = 7 * t677;
	t656 = 5 * t677;
	t657 = 7 * t679;
	t662 = 3 * t683;
	t665 = 3 * t684;
	t666 = 8 * t685;
	t686 = pkin(1) * t685;
	t702 = t568 + t690;
	t703 = -t725 + t777;
	t717 = -0.3e1 * t786 + t665 + t781;
	t720 = -0.6e1 * t725;
	t708 = ((t598 + t774) * t683 + t702) * t720 + (t650 + (-0.9e1 * t672 + (18 * t685)) * t679 + t717) * t683 + (t651 + t778) * t690 + t783;
	t719 = -0.4e1 * t725;
	t709 = t584 * t719;
	t710 = -(t662 + t603) * t801 + t734 * t601;
	t711 = -(t661 + ((5 * t679) + t591) * t805 + t603 * (t635 + t735)) * t801 + (t690 + (t775 + t779) * t683 + t656 + 0.2e1 * t798 + t685 * (t685 + t779)) * t601;
	t714 = t679 + t738;
	t715 = t640 + t739;
	t716 = -0.6e1 * t786 + (6 * t684) + t773;
	t718 = t575 * t719 + (t658 + t736) * t683 + t782;
	t721 = t608 * t750;
	t722 = t789 * t601;
	t724 = pkin(1) * t748;
	t727 = 0.20e2 / 0.3e1 * t679;
	t728 = ((-0.24e2 * (0.4e1 / 0.3e1 * t788 + t589 + t595) * t795 * t801 - 0.12e2 * (-0.8e1 / 0.3e1 * t722 + ((t636 + t715) * t601 - (0.4e1 / 0.3e1 * t683 + t638 + t739) * t801) * t755 + (-(t683 * t768) - 0.5e1 / 0.3e1 * t677 + t740 * t679 + t685 * t738) * t601 + (-t690 + (-t727 + t741) * t683 - (3 * t677) + t742 * t679 + t684) * t747 + (-t642 * t677 * t608 + ((t679 + t715) * t601 + (t805 - t768) * t747) * t600) * t763) * t787 + 0.24e2 * t596 * t722 + ((t662 + 0.3e1 / 0.2e1 * t679 + t737) * t601 + t606 * t801 / 0.2e1) * t724 - 0.6e1 * ((-(3 * t690) + (-t727 + t742) * t683 + t741 * t679 + t765) * t601 - 0.2e1 * (-0.5e1 / 0.3e1 * t690 + (-t679 + t740) * t683 + t685 * t714) * t801) * t788 - 0.6e1 * t711 * t759 - (t680 + ((21 * t679) + t591) * t690 + (t581 + t665 + (35 * t677) - 0.2e1 * t796) * t683 + t603 * (t655 + (t654 + t666 - 0.5e1 * t675) * t679 - t685 * t732)) * t601 + (0.7e1 * t680 + (t657 + t591) * t661 + (t581 + (21 * t677) + (9 * t684) - 0.6e1 * t796) * t683 + t797) * t801) * t560 + t576 * (0.16e2 * (t757 + t724 + (-8 * t677 + 12 * t785) * t609 + (-0.12e2 * pkin(1) * t693 + t686 * t811) * t644 - (6 * t785) + t769) * t795 + 0.24e2 * ((t685 - 0.2e1 / 0.3e1 * t683) * t757 + 0.14e2 * (-0.32e2 / 0.21e2 * (t685 + t683 / 0.4e1 + t679 / 0.4e1 - t672 / 0.8e1) * t725 + t690 / 0.7e1 + (0.16e2 / 0.21e2 * t679 + t776) * t683 + t677 / 0.7e1 + t776 * t679 + t684 - 0.3e1 / 0.7e1 * t786 + t671 / 0.42e2 - t674 / 0.42e2) * t788 + t595 * t709 - (t768 * t690) + (t593 - 0.10e2 / 0.3e1 * t677 + (2 * t684) - t786) * t683 + t568 * t791 + ((-0.2e1 / 0.3e1 * t725 + t685 + t638 + t622) * t748 + 0.6e1 * (-0.8e1 / 0.3e1 * (t622 + t637 + t777) * t725 + t690 / 0.3e1 + (0.4e1 / 0.3e1 * t685 + t636 + t623) * t683 + t684 + 0.2e1 / 0.3e1 * t785 - 0.2e1 / 0.3e1 * t786 - t677 / 0.3e1 + t671 / 0.18e2 - t674 / 0.18e2) * t600) * pkin(1)) * t787 + 0.16e2 * (-6 * t685 * t683 + t764) * t789 + 0.32e2 * (t582 * t790 + t584 * t606) * t753 + 0.24e2 * (t596 * t709 - t680 + (-t598 + t770) * t690 + (t593 + t765 + t809) * t683 + t685 * t568) * t788 + 0.8e1 * t708 * t759 - 0.8e1 * ((t657 + t778) * t690 + (t655 + (t654 + (10 * t685)) * t679 + t717) * t683 + t783) * t725 + (t690 ^ 2) + (t653 + t667 + (28 * t679)) * t680 + (t599 * t679 + (70 * t677) + t716) * t690 + (t599 * t677 + t716 * t658 + t773 * t669 - 0.6e1 * t684 * t672 + 0.4e1 * t686 ^ 2 + (28 * t693 ^ 2)) * t683 + t585 * t797) + (((0.4e1 * t800 + (t601 + t762) * t589 + t605 * t601 + (0.3e1 / 0.2e1 * t683 + t659 + t737) * t762) * t758 + 0.6e1 * ((0.2e1 * (t638 + t683 + t780) * t601 + pkin(3) * t745) * t756 + (-0.8e1 * t721 + 0.4e1 * ((t734 + t810) * t601 - (t662 + t714) * t801) * t600) * pkin(1) + t711) * t802) * t560 + t576 * (-0.32e2 * (t726 + (-0.4e1 * t642 * t750 + t807 + ((4 * t683) + t653 + t666) * t679) * t609 + (t622 - t679 + t703) * t744 + t582 * t791 + t584 * t605) * t794 - 0.8e1 * (t579 + (t584 * t790 + t571) * t749 + (t709 + (t658 + t774) * t683 + t702) * t743 + t708) * t802)) * t588) / ((-0.4e1 * (0.2e1 * t800 + (t806 + t683) * t801 + (-t768 + t589) * t601) * t787 + 0.8e1 * pkin(1) * t721 + ((pkin(2) * t807 + 0.8e1 * t679 * t689) * t643 + 0.4e1 * t693 * t745) * t609 - 0.4e1 * t710 * t759 - (t775 * t683 + t656 + t764 + 6 * t785) * t601 + (t661 + (t652 + 6 * t685) * t683 + t597) * t801) * t560 + t576 * (0.12e2 * (0.6e1 * (-0.4e1 / 0.9e1 * t725 + t685 + t683 / 0.3e1 + t637 + t675 / 0.9e1 - t672 / 0.9e1) * t788 + t595 * t582 + t575 * t791 + (t784 + (t675 / 0.6e1 + t621 + t703) * t600) * t763) * t787 + t579 + (t575 * t790 + t571) * t749 + t718 * t743 + ((t598 + t736) * t683 + t782) * t720 + t680 + (t651 + t733) * t690 + (t733 * t658 + t772 * t669 + t650 + t665) * t683 + t597 * t585) + ((t758 * t801 + 0.4e1 * (t751 * t808 + (t601 - t801) * t589 + t710) * t802) * t560 + t576 * (-0.8e1 * (t589 + t755 + t605) * t794 - 0.6e1 * (t767 * t755 + (t582 + t575) * t744 + t718) * t802)) * t588) / 0.4e1;
	t707 = t659 + t675 + t729;
	t712 = -pkin(3) + t752;
	t558 = (pkin(2) * t792 + t587 * t642) * t560 - (t590 + t707 + t719) * t799 + t712 * t590 + t707 * t752 + (t570 * t808 - t585 - t662 + t754) * pkin(3);
	t569 = t590 + t675 + t713;
	t559 = (-t712 + t799) * t560 + (t569 * t587 + t570 * t761) * t642 + (t569 * t644 + (0.4e1 * t609 - 0.2e1) * t587 * pkin(3)) * t601;
	t554 = (t558 * t728 - t559 * t560 / 0.4e1) * t746;
	t555 = (t558 * t560 / 0.4e1 + t559 * t728) * t746;
	t573 = t642 * t645 - t792;
	t574 = t644 * t645 + t793;
	t552 = t554 * t573 + t555 * t574;
	t553 = -t554 * t574 + t555 * t573;
	t723 = t552 * t643 + t645 * t553;
	t705 = t552 * t645 - t553 * t643;
	t1 = [t723, t705, 0, 0 + t802; -t705, t723, 0, t601 + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 18:58:37
	% EndTime: 2020-11-06 18:58:37
	% DurationCPUTime: 0.03s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t813 = cos(qJ(2));
	t812 = sin(qJ(2));
	t1 = [t813, -t812, 0, pkin(1) + 0; t812, t813, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-06 18:58:37
	% EndTime: 2020-11-06 18:58:37
	% DurationCPUTime: 0.21s
	% Computational Cost: add. (579->58), mult. (1218->66), div. (16->2), fcn. (306->6), ass. (0->43)
	t861 = -pkin(4) - pkin(5);
	t860 = -pkin(4) + pkin(5);
	t829 = cos(qJ(2));
	t859 = t829 / 0.2e1;
	t858 = pkin(2) * sin(qJ(1));
	t830 = cos(qJ(1));
	t857 = pkin(2) * t830;
	t856 = pkin(3) * t829;
	t827 = sin(qJ(2));
	t847 = t827 * t858;
	t844 = pkin(3) * t847;
	t822 = -0.2e1 * t844;
	t823 = pkin(1) - t857;
	t849 = pkin(1) * t857;
	t824 = -0.2e1 * t849;
	t835 = pkin(3) ^ 2;
	t850 = 0.2e1 * t856;
	t836 = pkin(2) ^ 2;
	t837 = pkin(1) ^ 2;
	t851 = t836 + t837;
	t855 = 0.1e1 / (t823 * t850 + t822 + t824 + t835 + t851) / pkin(4);
	t852 = t836 * t830 ^ 2;
	t848 = 0.2e1 * t852;
	t821 = t824 - t836 + t837 + t848;
	t825 = t829 ^ 2;
	t854 = t821 * t825;
	t853 = t823 * t829;
	t832 = pkin(5) ^ 2;
	t846 = t832 - 0.3e1 * t836 - t837;
	t845 = -t832 + t851;
	t843 = t835 + t845;
	t842 = -pkin(3) + t847;
	t833 = pkin(4) ^ 2;
	t841 = 0.3e1 * t835 + t833 + t845;
	t840 = -t833 + t843;
	t839 = t824 + t840;
	t820 = t824 + t833 + t843;
	t818 = sqrt(-0.4e1 * t835 * t854 + 0.4e1 * (t835 - t837) * t852 + 0.4e1 * t840 * t849 - t835 ^ 2 + 0.2e1 * (t833 + t846) * t835 - (t837 + (pkin(2) - t860) * (pkin(2) + t860)) * (t837 + (pkin(2) - t861) * (pkin(2) + t861)) + 0.4e1 * (-(t822 + t839) * t853 + t839 * t847) * pkin(3));
	t817 = (-t842 + t853) * t818 + (t823 * t820 + t821 * t850) * t827 + (t820 * t829 + (0.4e1 * t825 - 0.2e1) * t823 * pkin(3)) * t858;
	t816 = (t827 * t823 + t829 * t858) * t818 - (t824 + t841 - 0.4e1 * t844) * t853 + t842 * t824 + t841 * t847 + (-0.2e1 * t854 + t848 - t833 - t835 + t846) * pkin(3);
	t815 = (t816 * t859 - t827 * t817 / 0.2e1) * t855;
	t814 = (t827 * t816 / 0.2e1 + t817 * t859) * t855;
	t1 = [t815, -t814, 0, pkin(1) + 0 + t856; t814, t815, 0, pkin(3) * t827 + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end