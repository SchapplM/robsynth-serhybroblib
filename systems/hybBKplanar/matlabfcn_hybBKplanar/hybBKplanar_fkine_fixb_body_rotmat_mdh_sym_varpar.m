% Calculate forward kinematics (homogenous transformation matrices) for fixed-base
% hybBKplanar (for one body)
% Use Code from Maple symbolic Code Generation
% 
% Input:
% qJ [3x1]
%   Generalized joint coordinates (joint angles)
% link_index [1x1 uint8]
%   index of the body frame to be returned (0=base).
% pkin [6x1]
%   kinematic parameters (e.g. lengths of the links)
%   pkin=[AB,AE,BC,CD,CF,ED]';
% 
% Output:
% Tc_mdh [4x4]
%   homogenous transformation matrices for the body frame of "link_index"

% Quelle: HybrDyn-Toolbox
% Datum: 2020-11-07 20:41
% Revision: 12242ebb408e5977b35a5f145c3ba6f0975bce41 (2020-11-07)
% Moritz Schappler, moritz.schappler@imes.uni-hannover.de
% (C) Institut für Mechatronische Systeme, Universität Hannover

function Tc_mdh = hybBKplanar_fkine_fixb_body_rotmat_mdh_sym_varpar(qJ, link_index, pkin)
%% Coder Information
%#codegen
%$cgargs {zeros(3,1),uint8(0),zeros(6,1)}
assert(isreal(qJ) && all(size(qJ) == [3 1]), ...
  'hybBKplanar_fkine_fixb_body_rotmat_mdh_sym_varpar: qJ has to be [3x1] (double)');
assert(isa(link_index,'uint8') && all(size(link_index) == [1 1]), ...
	'hybBKplanar_fkine_fixb_body_rotmat_mdh_sym_varpar: link_index has to be [1x1] uint8');
assert(isreal(pkin) && all(size(pkin) == [6 1]), ...
  'hybBKplanar_fkine_fixb_body_rotmat_mdh_sym_varpar: pkin has to be [6x1] (double)');
Tc_mdh=NaN(4,4);
%% Symbolic Calculation
if link_index == 0
	% From fkine_0_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:31:35
	% EndTime: 2020-11-07 20:31:35
	% DurationCPUTime: 0.01s
	% Computational Cost: add. (0->0), mult. (0->0), div. (0->0), fcn. (0->0), ass. (0->1)
	t1 = [1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 1
	% From fkine_1_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:31:35
	% EndTime: 2020-11-07 20:31:36
	% DurationCPUTime: 0.06s
	% Computational Cost: add. (1->1), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t557 = cos(qJ(1));
	t556 = sin(qJ(1));
	t1 = [t557, -t556, 0, 0; t556, t557, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 2
	% From fkine_2_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:31:36
	% EndTime: 2020-11-07 20:31:39
	% DurationCPUTime: 3.50s
	% Computational Cost: add. (13582->385), mult. (40346->461), div. (112->4), fcn. (4682->6), ass. (0->199)
	t817 = 4 * pkin(3);
	t679 = pkin(6) ^ 2;
	t630 = -t679 / 0.3e1;
	t682 = pkin(4) ^ 2;
	t816 = t630 - t682 / 0.3e1;
	t678 = t679 ^ 2;
	t681 = t682 ^ 2;
	t815 = -t678 / 0.6e1 + t681 / 0.6e1;
	t651 = cos(qJ(2));
	t616 = t651 ^ 2;
	t814 = -0.2e1 * t616;
	t686 = pkin(3) ^ 2;
	t684 = t686 ^ 2;
	t813 = 4 * t684;
	t812 = 2 * t686;
	t665 = 6 * t686;
	t690 = (pkin(2) ^ 2);
	t811 = 2 * t690;
	t692 = (pkin(1) ^ 2);
	t676 = 2 * t692;
	t697 = t690 ^ 2;
	t668 = 5 * t697;
	t810 = -pkin(4) - pkin(6);
	t809 = -pkin(4) + pkin(6);
	t650 = sin(qJ(1));
	t608 = pkin(2) * t650;
	t652 = cos(qJ(1));
	t808 = pkin(2) * t652;
	t649 = sin(qJ(2));
	t807 = pkin(3) * t649;
	t607 = pkin(3) * t651;
	t700 = pkin(3) * t686;
	t756 = t686 * t608;
	t806 = (-t649 * t700 + t756) * t616;
	t594 = pkin(1) - t808;
	t805 = t594 * t651;
	t675 = 3 * t692;
	t777 = t679 + t682;
	t598 = t675 - t777;
	t804 = t598 * t686;
	t610 = t686 + t692;
	t736 = -t679 + t610;
	t593 = -t682 + t736;
	t604 = t610 ^ 2;
	t803 = t604 * t593;
	t802 = t777 * t692;
	t619 = t652 ^ 2;
	t801 = t619 ^ 2 * t697;
	t696 = pkin(2) * t690;
	t800 = t652 * t619 * t696;
	t799 = t619 * t690;
	t798 = t649 * t650;
	t797 = t650 * t651;
	t796 = (pkin(1) - pkin(3)) * (pkin(1) + pkin(3));
	t795 = (pkin(1) + pkin(2)) * (pkin(1) - pkin(2));
	t794 = t684 * t616 ^ 2;
	t793 = t686 * t616;
	t792 = t692 * t679;
	t791 = t692 * t686;
	t615 = t651 * t616;
	t790 = t700 * t615;
	t633 = -0.3e1 / 0.2e1 * t679;
	t687 = t696 ^ 2;
	t691 = t692 ^ 2;
	t775 = t684 + t691;
	t787 = t678 / 0.2e1 - t681 / 0.2e1;
	t789 = t610 * ((t633 + t676) * t686 - 0.3e1 / 0.2e1 * t792 + t775 + t787) + t687;
	t637 = 0.2e1 / 0.3e1 * t682;
	t632 = -0.2e1 / 0.3e1 * t679;
	t741 = t632 + t610;
	t788 = t610 * (t637 + t741) + t697;
	t628 = -t679 / 0.6e1;
	t786 = t628 - t682 / 0.6e1;
	t642 = -0.2e1 / 0.3e1 * t682;
	t785 = t632 + t642;
	t784 = t633 + t675;
	t602 = -t686 / 0.3e1 + t692;
	t647 = t690 / 0.2e1;
	t783 = t647 + t692;
	t782 = 0.4e1 / 0.7e1 * t692 - t679 / 0.7e1;
	t659 = 10 * t686;
	t781 = t659 + t676;
	t612 = -3 * t686 + t692;
	t780 = t676 - t679;
	t779 = t678 - t681;
	t778 = -t679 + t682;
	t776 = t679 - t692;
	t774 = t686 - t692;
	t773 = -t690 + t692;
	t772 = t690 + t692;
	t771 = t691 - t684;
	t770 = t691 + t697;
	t769 = 0.4e1 * pkin(1);
	t768 = 0.2e1 * t807;
	t767 = 0.2e1 * t607;
	t766 = pkin(1) * t808;
	t765 = pkin(1) * t607;
	t764 = 0.8e1 * t800;
	t763 = 0.2e1 * t799;
	t762 = 0.8e1 * t794;
	t761 = -0.4e1 * t793;
	t760 = 0.4e1 * t793;
	t759 = pkin(1) * t790;
	t758 = pkin(2) * t798;
	t757 = t700 * t608;
	t755 = 0.12e2 * t793;
	t754 = 0.16e2 * t790;
	t753 = -t807 / 0.2e1;
	t732 = pkin(3) * t758;
	t589 = -0.2e1 * t732;
	t597 = -0.2e1 * t766;
	t737 = t686 + t772;
	t752 = 0.1e1 / (t594 * t767 + t589 + t597 + t737) / pkin(6) / pkin(4) ^ 2;
	t751 = t649 * t795;
	t596 = 0.2e1 * t765;
	t750 = 0.4e1 * t765;
	t749 = 0.6e1 * t765;
	t748 = 0.4e1 / 0.3e1 * t679 + 0.4e1 / 0.3e1 * t682 - (2 * t692);
	t674 = 4 * t692;
	t747 = 0.2e1 / 0.3e1 * t679 + t637 + t674;
	t638 = t682 / 0.3e1;
	t746 = t679 / 0.3e1 + t638 + t676;
	t745 = t692 + t786;
	t744 = t692 + t816;
	t631 = -t679 / 0.2e1;
	t743 = t631 - t682 / 0.2e1 + t692;
	t742 = t632 + t637 + t676;
	t666 = 3 * t686;
	t740 = t666 + t772;
	t739 = t675 + t778;
	t738 = t682 + t776;
	t577 = t597 + t763 + t773;
	t670 = -3 * t690;
	t713 = t690 + t593;
	t711 = t597 + t713;
	t567 = sqrt(t577 * t761 + 0.4e1 * t774 * t799 + 0.4e1 * t713 * t766 - t684 + (t670 + t738) * t812 - (t692 + (pkin(2) - t809) * (pkin(2) + t809)) * (t692 + (pkin(2) - t810) * (pkin(2) + t810)) + (-(t589 + t711) * t805 + t711 * t758) * t817);
	t575 = t780 * t686 + t775 - t792 - t815;
	t603 = t692 - t690 / 0.3e1;
	t578 = t603 * t589;
	t582 = t630 + t638 + t737;
	t583 = t594 + t607;
	t613 = t670 + t692;
	t733 = 0.8e1 * t759;
	t586 = t613 * t733;
	t588 = 0.10e2 * t804;
	t591 = t631 + t737;
	t592 = t682 + t736;
	t595 = pkin(1) + t607;
	t600 = (t674 + t679) * t686;
	t605 = 0.10e2 / 0.3e1 * t686;
	t606 = -0.30e2 * t679 + (60 * t692);
	t629 = -t679 / 0.4e1;
	t643 = 0.4e1 / 0.3e1 * t686;
	t644 = t686 / 0.3e1;
	t645 = t686 / 0.2e1;
	t657 = 15 * t684;
	t658 = 15 * t686;
	t660 = -0.2e1 * t679;
	t661 = -0.5e1 * t679;
	t662 = 7 * t684;
	t663 = 5 * t684;
	t664 = 7 * t686;
	t669 = 3 * t690;
	t672 = 3 * t691;
	t673 = 8 * t692;
	t693 = pkin(1) * t692;
	t709 = t575 + t697;
	t710 = -t732 + t783;
	t724 = -0.3e1 * t792 + t672 + t787;
	t727 = -0.6e1 * t732;
	t715 = ((t605 + t780) * t690 + t709) * t727 + (t657 + (-0.9e1 * t679 + (18 * t692)) * t686 + t724) * t690 + (t658 + t784) * t697 + t789;
	t726 = -0.4e1 * t732;
	t716 = t591 * t726;
	t717 = -(t669 + t610) * t807 + t740 * t608;
	t718 = -(t668 + ((5 * t686) + t598) * t811 + (t642 + t741) * t610) * t807 + (t697 + (t781 + t785) * t690 + t663 + 0.2e1 * t804 + t692 * (t692 + t785)) * t608;
	t721 = t686 + t744;
	t722 = t647 + t745;
	t723 = -0.6e1 * t792 + (6 * t691) + t779;
	t725 = t582 * t726 + (t665 + t742) * t690 + t788;
	t728 = t615 * t757;
	t729 = t794 * t608;
	t731 = pkin(1) * t754;
	t734 = 0.20e2 / 0.3e1 * t686;
	t735 = ((-0.24e2 * (0.4e1 / 0.3e1 * t793 + t596 + t602) * t801 * t807 - 0.12e2 * (-0.8e1 / 0.3e1 * t729 + ((t643 + t722) * t608 - (0.4e1 / 0.3e1 * t690 + t645 + t745) * t807) * t760 + (-(t690 * t774) - 0.5e1 / 0.3e1 * t684 + t746 * t686 + t692 * t744) * t608 + (-t697 + (-t734 + t747) * t690 - (3 * t684) + t748 * t686 + t691) * t753 + (-t649 * t684 * t615 + ((t686 + t722) * t608 + (t811 - t774) * t753) * t607) * t769) * t799 + 0.24e2 * t603 * t729 + ((t669 + 0.3e1 / 0.2e1 * t686 + t743) * t608 + t613 * t807 / 0.2e1) * t731 - 0.6e1 * ((-(3 * t697) + (-t734 + t748) * t690 + t747 * t686 + t771) * t608 - 0.2e1 * (-0.5e1 / 0.3e1 * t697 + (-t686 + t746) * t690 + t692 * t721) * t807) * t793 - 0.6e1 * t718 * t765 - (t687 + ((21 * t686) + t598) * t697 + (t588 + t672 + (35 * t684) - 0.2e1 * t802) * t690 + (t662 + (t661 + t673 - 0.5e1 * t682) * t686 - t692 * t738) * t610) * t608 + (0.7e1 * t687 + (t664 + t598) * t668 + (t588 + (21 * t684) + (9 * t691) - 0.6e1 * t802) * t690 + t803) * t807) * t567 + t583 * (0.16e2 * (t762 + t731 + (-8 * t684 + 12 * t791) * t616 + (-0.12e2 * pkin(1) * t700 + t693 * t817) * t651 - (6 * t791) + t775) * t801 + 0.24e2 * ((t692 - 0.2e1 / 0.3e1 * t690) * t762 + 0.14e2 * (-0.32e2 / 0.21e2 * (t692 + t690 / 0.4e1 + t686 / 0.4e1 - t679 / 0.8e1) * t732 + t697 / 0.7e1 + (0.16e2 / 0.21e2 * t686 + t782) * t690 + t684 / 0.7e1 + t782 * t686 + t691 - 0.3e1 / 0.7e1 * t792 + t678 / 0.42e2 - t681 / 0.42e2) * t793 + t602 * t716 - (t774 * t697) + (t600 - 0.10e2 / 0.3e1 * t684 + (2 * t691) - t792) * t690 + t575 * t796 + ((-0.2e1 / 0.3e1 * t732 + t692 + t645 + t629) * t754 + 0.6e1 * (-0.8e1 / 0.3e1 * (t629 + t644 + t783) * t732 + t697 / 0.3e1 + (0.4e1 / 0.3e1 * t692 + t643 + t630) * t690 + t691 + 0.2e1 / 0.3e1 * t791 - 0.2e1 / 0.3e1 * t792 - t684 / 0.3e1 + t678 / 0.18e2 - t681 / 0.18e2) * t607) * pkin(1)) * t799 + 0.16e2 * (-6 * t692 * t690 + t770) * t794 + 0.32e2 * (t589 * t795 + t591 * t613) * t759 + 0.24e2 * (t603 * t716 - t687 + (-t605 + t776) * t697 + (t600 + t771 + t815) * t690 + t692 * t575) * t793 + 0.8e1 * t715 * t765 - 0.8e1 * ((t664 + t784) * t697 + (t662 + (t661 + (10 * t692)) * t686 + t724) * t690 + t789) * t732 + (t697 ^ 2) + (t660 + t674 + (28 * t686)) * t687 + (t606 * t686 + (70 * t684) + t723) * t697 + (t606 * t684 + t723 * t665 + t779 * t676 - 0.6e1 * t691 * t679 + 0.4e1 * t693 ^ 2 + (28 * t700 ^ 2)) * t690 + t592 * t803) + (((0.4e1 * t806 + (t608 + t768) * t596 + t612 * t608 + (0.3e1 / 0.2e1 * t690 + t666 + t743) * t768) * t764 + 0.6e1 * ((0.2e1 * (t645 + t690 + t786) * t608 + pkin(3) * t751) * t761 + (-0.8e1 * t728 + 0.4e1 * ((t740 + t816) * t608 - (t669 + t721) * t807) * t607) * pkin(1) + t718) * t808) * t567 + t583 * (-0.32e2 * (t733 + (-0.4e1 * t649 * t757 + t813 + ((4 * t690) + t660 + t673) * t686) * t616 + (t629 - t686 + t710) * t750 + t589 * t796 + t612 * t591) * t800 - 0.8e1 * (t586 + (t591 * t795 + t578) * t755 + (t716 + (t665 + t780) * t690 + t709) * t749 + t715) * t808)) * t595) / ((-0.4e1 * (0.2e1 * t806 + (t812 + t690) * t807 + (-t774 + t596) * t608) * t799 + 0.8e1 * pkin(1) * t728 + ((pkin(2) * t813 + 0.8e1 * t686 * t696) * t650 + 0.4e1 * t700 * t751) * t616 - 0.4e1 * t717 * t765 - (t781 * t690 + t663 + t770 + 6 * t791) * t608 + (t668 + (t659 + 6 * t692) * t690 + t604) * t807) * t567 + t583 * (0.12e2 * (0.6e1 * (-0.4e1 / 0.9e1 * t732 + t692 + t690 / 0.3e1 + t644 + t682 / 0.9e1 - t679 / 0.9e1) * t793 + t602 * t589 + t582 * t796 + (t790 + (t682 / 0.6e1 + t628 + t710) * t607) * t769) * t799 + t586 + (t582 * t795 + t578) * t755 + t725 * t749 + ((t605 + t742) * t690 + t788) * t727 + t687 + (t658 + t739) * t697 + (t739 * t665 + t778 * t676 + t657 + t672) * t690 + t604 * t592) + ((t764 * t807 + 0.4e1 * (t756 * t814 + (t608 - t807) * t596 + t717) * t808) * t567 + t583 * (-0.8e1 * (t596 + t760 + t612) * t800 - 0.6e1 * (t773 * t760 + (t589 + t582) * t750 + t725) * t808)) * t595) / 0.4e1;
	t720 = t772 + t778;
	t714 = t666 + t720;
	t719 = -pkin(3) + t758;
	t565 = (pkin(2) * t797 + t594 * t649) * t567 - (t597 + t714 + t726) * t805 + t719 * t597 + t714 * t758 + (t577 * t814 - t592 - t669 + t763) * pkin(3);
	t576 = t597 + t686 + t720;
	t566 = (-t719 + t805) * t567 + (t576 * t594 + t577 * t767) * t649 + (t576 * t651 + (0.4e1 * t616 - 0.2e1) * t594 * pkin(3)) * t608;
	t561 = (t565 * t735 - t566 * t567 / 0.4e1) * t752;
	t562 = (t565 * t567 / 0.4e1 + t566 * t735) * t752;
	t580 = t649 * t652 - t797;
	t581 = t651 * t652 + t798;
	t559 = t561 * t580 + t562 * t581;
	t560 = -t561 * t581 + t562 * t580;
	t730 = t559 * t650 + t652 * t560;
	t712 = t559 * t652 - t560 * t650;
	t1 = [t730, t712, 0, 0 + t808; -t712, t730, 0, t608 + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 3
	% From fkine_3_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:31:39
	% EndTime: 2020-11-07 20:31:39
	% DurationCPUTime: 0.02s
	% Computational Cost: add. (2->2), mult. (0->0), div. (0->0), fcn. (4->2), ass. (0->3)
	t819 = cos(qJ(2));
	t818 = sin(qJ(2));
	t1 = [t819, -t818, 0, pkin(1) + 0; t818, t819, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 4
	% From fkine_4_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:31:39
	% EndTime: 2020-11-07 20:31:39
	% DurationCPUTime: 0.13s
	% Computational Cost: add. (579->58), mult. (1218->66), div. (16->2), fcn. (306->6), ass. (0->43)
	t867 = -pkin(4) - pkin(6);
	t866 = -pkin(4) + pkin(6);
	t835 = cos(qJ(2));
	t865 = -t835 / 0.2e1;
	t864 = pkin(2) * sin(qJ(1));
	t836 = cos(qJ(1));
	t863 = pkin(2) * t836;
	t862 = pkin(3) * t835;
	t833 = sin(qJ(2));
	t853 = t833 * t864;
	t850 = pkin(3) * t853;
	t828 = -0.2e1 * t850;
	t829 = pkin(1) - t863;
	t855 = pkin(1) * t863;
	t830 = -0.2e1 * t855;
	t841 = pkin(3) ^ 2;
	t856 = 0.2e1 * t862;
	t842 = pkin(2) ^ 2;
	t843 = pkin(1) ^ 2;
	t857 = t842 + t843;
	t861 = 0.1e1 / (t829 * t856 + t828 + t830 + t841 + t857) / pkin(4);
	t858 = t842 * t836 ^ 2;
	t854 = 0.2e1 * t858;
	t827 = t830 - t842 + t843 + t854;
	t831 = t835 ^ 2;
	t860 = t827 * t831;
	t859 = t829 * t835;
	t838 = pkin(6) ^ 2;
	t852 = t838 - 0.3e1 * t842 - t843;
	t851 = -t838 + t857;
	t849 = t841 + t851;
	t848 = -pkin(3) + t853;
	t839 = pkin(4) ^ 2;
	t847 = 0.3e1 * t841 + t839 + t851;
	t846 = -t839 + t849;
	t845 = t830 + t846;
	t826 = t830 + t839 + t849;
	t824 = sqrt(-0.4e1 * t841 * t860 + 0.4e1 * (t841 - t843) * t858 + 0.4e1 * t846 * t855 - t841 ^ 2 + 0.2e1 * (t839 + t852) * t841 - (t843 + (pkin(2) - t866) * (pkin(2) + t866)) * (t843 + (pkin(2) - t867) * (pkin(2) + t867)) + 0.4e1 * (-(t828 + t845) * t859 + t845 * t853) * pkin(3));
	t823 = (-t848 + t859) * t824 + (t829 * t826 + t827 * t856) * t833 + (t826 * t835 + (0.4e1 * t831 - 0.2e1) * t829 * pkin(3)) * t864;
	t822 = (t833 * t829 + t835 * t864) * t824 - (t830 + t847 - 0.4e1 * t850) * t859 + t848 * t830 + t847 * t853 + (-0.2e1 * t860 + t854 - t839 - t841 + t852) * pkin(3);
	t821 = (t822 * t865 + t833 * t823 / 0.2e1) * t861;
	t820 = (-t833 * t822 / 0.2e1 + t823 * t865) * t861;
	t1 = [t821, -t820, 0, pkin(1) + 0 + t862; t820, t821, 0, pkin(3) * t833 + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
elseif link_index == 5
	% From fkine_5_floatb_twist_rotmat_matlab.m
	% OptimizationMode: 2
	% StartTime: 2020-11-07 20:31:39
	% EndTime: 2020-11-07 20:31:39
	% DurationCPUTime: 0.27s
	% Computational Cost: add. (1449->62), mult. (3052->72), div. (40->2), fcn. (770->8), ass. (0->47)
	t922 = -pkin(4) - pkin(6);
	t921 = -pkin(4) + pkin(6);
	t886 = cos(qJ(2));
	t920 = -t886 / 0.2e1;
	t919 = pkin(2) * sin(qJ(1));
	t887 = cos(qJ(1));
	t918 = pkin(2) * t887;
	t917 = pkin(3) * t886;
	t883 = sin(qJ(2));
	t908 = t883 * t919;
	t905 = pkin(3) * t908;
	t877 = -0.2e1 * t905;
	t878 = pkin(1) - t918;
	t910 = pkin(1) * t918;
	t879 = -0.2e1 * t910;
	t892 = pkin(3) ^ 2;
	t911 = 0.2e1 * t917;
	t893 = pkin(2) ^ 2;
	t894 = pkin(1) ^ 2;
	t912 = t893 + t894;
	t916 = 0.1e1 / (t878 * t911 + t877 + t879 + t892 + t912) / pkin(4);
	t913 = t893 * t887 ^ 2;
	t909 = 0.2e1 * t913;
	t876 = t879 - t893 + t894 + t909;
	t880 = t886 ^ 2;
	t915 = t876 * t880;
	t914 = t878 * t886;
	t889 = pkin(6) ^ 2;
	t907 = t889 - 0.3e1 * t893 - t894;
	t906 = -t889 + t912;
	t890 = pkin(4) ^ 2;
	t903 = t892 + t906;
	t900 = -t890 + t903;
	t898 = t879 + t900;
	t873 = sqrt(-0.4e1 * t892 * t915 + 0.4e1 * (t892 - t894) * t913 + 0.4e1 * t900 * t910 - t892 ^ 2 + 0.2e1 * (t890 + t907) * t892 - (t894 + (pkin(2) - t921) * (pkin(2) + t921)) * (t894 + (pkin(2) - t922) * (pkin(2) + t922)) + 0.4e1 * (-(t877 + t898) * t914 + t898 * t908) * pkin(3));
	t901 = 0.3e1 * t892 + t890 + t906;
	t902 = -pkin(3) + t908;
	t896 = (t883 * t878 + t886 * t919) * t873 - (t879 + t901 - 0.4e1 * t905) * t914 + t902 * t879 + t901 * t908 + (-0.2e1 * t915 + t909 - t890 - t892 + t907) * pkin(3);
	t875 = t879 + t890 + t903;
	t897 = (-t902 + t914) * t873 + (t878 * t875 + t876 * t911) * t883 + (t875 * t886 + (0.4e1 * t880 - 0.2e1) * t878 * pkin(3)) * t919;
	t869 = (-t883 * t896 / 0.2e1 + t897 * t920) * t916;
	t870 = (t896 * t920 + t883 * t897 / 0.2e1) * t916;
	t882 = sin(qJ(3));
	t885 = cos(qJ(3));
	t904 = -t869 * t882 + t870 * t885;
	t899 = t869 * t885 + t870 * t882;
	t1 = [t904, -t899, 0, t870 * pkin(5) + pkin(1) + t917 + 0; t899, t904, 0, pkin(3) * t883 + t869 * pkin(5) + 0; 0, 0, 1, 0; 0, 0, 0, 1;];
	Tc_mdh = t1;
end