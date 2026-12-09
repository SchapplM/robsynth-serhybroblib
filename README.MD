# Library of hybrid robots

This repository contains a collection of models of hybrid robots (serial robots with parallel substructures or other kinematic constraints).
The models are derived analytically and are available with kinematics and dynamics in symbolic form and as Matlab code. They are therefore suitable for feedforward control and model-based controllers in real-time control systems (e.g. PLC or Simulink).

Moritz Schappler, moritz.schappler@imes.uni-hannover.de, 2018-04  
(C) Institute of Mechatronic Systems, Leibniz University Hannover


## Usage

To use this repository, the path has to be initialized with the script `hybroblib_path_init.m` from the root folder.
The individual stored models can then be checked with the test scripts in the respective folders.
The Matlab code for kinematics and dynamics can either be used directly in a Simulink-based feedforward/feedback control of the robots or be translated automatically to PLC code.

### Dependencies

The Matlab test scripts of the robot models require the following toolboxes, whose path has to be initialized in Matlab (in this order):

* Matlab toolbox: [GitHub](https://github.com/SchapplM/matlab_toolbox), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-material/matlab-toolbox)
* External dependencies: [GitHub](https://github.com/SchapplM/robotics-dep-ext), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-material/matlab-ext)
* Geometry toolbox: [GitHub](https://github.com/SchapplM/robotics-dep-geometry), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-material/geometrie-toolbox)
* Trajectory toolbox: [GitHub](https://github.com/SchapplM/robotics-dep-traj), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-material/trajektorien-toolbox)
* Robotics toolbox: [GitHub](https://github.com/SchapplM/robotics-toolbox), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-gruppe-robotik/matlab-robotik-toolbox) 
* Maple toolbox for dynamics of robots: [GitHub](https://github.com/SchapplM/robsynth-modelgen), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-gruppe-robotik/hybriddyn)
  * Always needed for creating the template functions, also without Maple

The following steps are necessary to generate the models with Maple:
* Set up the model-generation toolbox: [GitHub](https://github.com/SchapplM/robsynth-modelgen), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-gruppe-robotik/hybriddyn)
* Create the path definition in the file `hybrdyn_repo_path` (without ending) following the hints in `hybrdyn_repo_path.template`
* The generation is easier on Linux, but the procedure is also possible with a Bash on Windows (e.g. Windows Subsystem for Linux).

Note: the symbolically generated code itself can be run without dependencies.

## Structure

The folder `systems` contains subfolders with system models of different robots:

* systems/fourbar1
* systems/palh1m1
* systems/palh2m1
* ...

Each of these folders contains the folders `matlabfcn_...` with the generated Matlab functions and `codegen` with the input for the code generation, a test script `..._test.m` and the file `models.csv` with parameters.

For each of the robots there are different implementations of the kinematic constraints in a further subfolder. The kind of implementation is appended to the robot name as an abbreviation:

* ...IC (derivation of the dynamics with implicit constraint equations and projection of the full dynamics onto the minimal coordinates, "implicit constraints")
* ...TE (derivation of the dynamics in minimal coordinates by trigonometric elimination of the dependent (passive) joint angles in the Lagrangian)
* ...DE1 (derivation of the dynamics in minimal coordinates by direct elimination of the dependent coordinates)
* ...DE2 (derivation as in DE1, but the minimal coordinates are only substituted after trigonometric addition theorems have been applied for parallel rotation axes)

The approaches are described in [SchapplerLilHad2019](#quellen) and in the documentation of the repository of the Maple toolbox ([GitHub](https://github.com/SchapplM/robsynth-modelgen), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-gruppe-robotik/hybriddyn)). The dynamics is generally derived with the Lagrange equations of the second kind.

### Test functions

The folders of the robots contain test scripts with example calls and visualizations.
The script `hybroblib_test_all_models.m` calls all test functions one after the other and serves as an overall test of this repository.

### Code generation

The complete code generation for all robots is started with `hybroblib_codegen_all_models.sh`. A single robot can be selected by modifying this script.

For each robot model there is a subfolder `codegen` with manually created definitions and derivations of the kinematic constraints. For each robot there are the Bash scripts
* `prepare_maple_repo.sh` for copying the definition files to the Maple toolbox,
* `generate_maple_code.sh` for generating the code in the Maple toolbox for all implementations,
* `copy_generated_code.sh` for copying the generated code back to this database.

The code only has to be generated when a model is changed or created, because the resulting Matlab functions are checked in to this repository.

For each robot, a file `...kinematic_parameter_values.m` and `...kinematic_constraints_matlab.m` is stored. They only serve to run the test functions in the repository of the Maple toolbox automatically.

For each robot there are two definition files `robot_env_...` with the ending OL ("open loop", without kinematic constraints) and CL ("closed loop", with inserted minimal coordinates for eliminating the constraints). The copy script `prepare_maple_repo.sh` adapts these files to the specific implementations, so that the information is stored in only one place.
The definition file with the ending IC ("implicit constraints") generates the dynamics of the closed structure from the open structure with the implicitly defined kinematic constraints.

The Maple worksheets `...TE_kinematic_constraints.mw`, `...DE_kinematic_constraints.mw` and `...IC_kinematic_constraints_implicit.mw` contain definitions of the respective kinematic constraints. The files of the same name with the ending `.mpl` contain a copy of the code (exported in Maple) and are copied to the repository of the Maple toolbox. For the structure of the files, see the documentation of the repository of the Maple toolbox ([GitHub](https://github.com/SchapplM/robsynth-modelgen), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-gruppe-robotik/hybriddyn)).

### Functions

Using the database:

* `hybroblib_create_robot_class.m`: create an instance of a Matlab class for a robot, which then allows further computations with the robot model
* `hybroblib_create_template_functions.m`: create function files from templates that do not directly need symbolic computations (e.g. gradient-based inverse kinematics).
* `hybroblib_update_template_functions.m`: Update the template functions to the newest version. They are generated once and are not refreshed afterwards, so an interface change in the robotics repository stays unnoticed until the compiled function rejects the call. The version stated in the template is the reference; an outdated file is regenerated and recompiled.
* `hybroblib_systems_list.m`: list of the systems in the database

### Overview files

All information of the robot library is stored in csv files (separator: semicolon). This allows automatic processing and version control.

#### List of robot parameters for one robot model

The file `systems/robotname/models.csv` contains possible robot parameters for the corresponding robot model.

The table contains numerical values of the individual kinematics parameters from the variable `pkin` of the repository of the Maple toolbox and further robot data such as joint limits and, where applicable, payload or mass.

## List of robot models

### Overview

The following robots and mechanisms have been tested successfully so far:

| Robot | Folder name | Kind of test | Implemented methods |
| ---     | ---              | ---           | ---                     |
| [Four-bar linkage with revolute joints](#system_fourbar1) | fourbar1 | Plausibility/visualization, comparison expl./impl. | TE, DE, IC |
| [Parallelogram](#system_fourbar2) | fourbar2 | Comparison via palh3m2 | TE, DE, IC |
| [Four-bar linkage with prismatic joint](#system_fourbarpris) | fourbarpris | Plausibility/visualization, comparison expl./impl. | TE, DE, IC |
| [Upright turning four-bar linkage](#system_fourbar1turn) | fourbar1turn | Validation in student thesis Shan | TE, DE, IC |
| [Five-bar linkage](#system_fivebar1) | fivebar1 | Plausibility/visualization/comparison via picker2Dm1 | TE, DE, IC |
| [2T0R palletizing robot](#system_picker2D) (2 parallelograms, 1 five-bar linkage) | picker2Dm1, picker2Dm2 | Plausibility/visualization | TE, DE, IC |
| [3T1R palletizing robot](#system_palh1) (3 parallelograms) | palh1m1, palh1m2 | Plausibility/visualization, kinematics | TE, DE, IC |
| [3T1R palletizing robot](#system_palh2) (equivalent serial model) | palh2m1, palh2m2 | Kinematics, comparison of the DE implementations | Elim.+IC |
| [3T1R palletizing robot](#system_palh3) (2 parallelograms) | palh3m1, palh3m2 | Plausibility | TE, DE, IC |
| [Planar hybrid PKM leg chain](#system_hybBK) (parallelogram five-bar linkage) | hybBKplanar | Master's thesis Brünger | TE |
| [Spatial hybrid PKM leg chain](#system_hybBK) (parallelogram five-bar linkage) | hybBKspatial | Master's thesis Brünger | TE |

### Four-bar linkage with revolute joints <a name="system_fourbar1"></a> 

The four-bar linkage (with revolute joints) serves as a general example and as a component of more complex robots.

| Four-bar linkage |  |
| ---     | --- |
| Model name | fourbar1 |
| Minimal coordinates / degree of freedom | 1 |
| Number of closed loops | 1 |

### Parallelogram <a name="system_fourbar2"></a> 

The parallelogram serves as a general example and as a component of more complex robots.

| Parallelogram |  |
| ---     | ---  |
| Model name | fourbar2 |
| Minimal coordinates / degree of freedom | 1 |
| Number of closed loops | 1 |

### Four-bar linkage with prismatic joint <a name="system_fourbarpris"></a> 

This four-bar linkage (with one prismatic joint) serves as a component of more complex robots. The mechanism is not a general slider-crank, because the fixed link lies between the revolute joints.

| Four-bar linkage |  |
| ---     | ---  |
| Model name | fourbarpris |
| Minimal coordinates / degree of freedom | 1 |
| Number of closed loops | 1 |

### Five-bar linkage with revolute joints <a name="system_fivebar1"></a> 

The five-bar linkage (with revolute joints) serves as a general example and as a component of more complex robots. The symbolic solution is still computationally very expensive, and so are the robots computed from it.

| Five-bar linkage |  |
| ---     | ---  |
| Model name | fivebar1 |
| Minimal coordinates / degree of freedom | 2 |
| Number of closed loops | 1 |


### Upright turning four-bar linkage <a name="system_fourbar1turn"></a> 

The general four-bar linkage is set upright by an additional revolute joint. This model serves to test the kinematic constraints of a part of a spatial palletizing robot.

| Upright turning four-bar linkage |  |
| ---     | ---  |
| Model name | fourbar1turn |
| Minimal coordinates / degree of freedom | 2 |
| Number of closed loops | 1 |


### Planar palletizing robot <a name="system_picker2D"></a> 

This planar palletizing robot ("picker") has two Cartesian DoF with fixed orientation.

| 2T0R palletizer |  | Remark |
| ---     | ---  | ---  |
| Model name | picker2Dm1 | Based on the general four-bar linkage `fourbar1` |
| Model name | picker2Dm2 | Based on the parallelogram `fourbar2` |
| Minimal coordinates / degree of freedom | 2 |
| Number of closed loops | 3 | 2 parallelograms, 1 five-bar linkage |
| End-effector DoF | 2 | only translational in the plane |

This kinematics is used, among others, in the following real robots:

* [Codian D2](https://www.codian-robotics.com/de/roboter/d2-roboter/)
* [TrioWin TDR2040](http://en.triowin.com/tdr-series2-axisparallelrobot-15268685491267769.html)

### Palletizing robot with three parallelograms <a name="system_palh1"></a> 

This palletizing robot has four Cartesian DoF (three translations, one rotation about the vertical axis). The design with three parallelograms is mainly used for large payloads.

| 3T1R palletizer |  | Remark |
| ---     | --- | --- |
| Model name | palh1m1 | Based on the general four-bar linkage `fourbar1` |
| Model name | palh1m2 | Based on the parallelogram `fourbar2` |
| Minimal coordinates / degree of freedom | 4 |
| Number of closed loops | 3 | 3 parallelograms |
| Drives | 4 | The third parallelogram moves one drive downwards |
| End-effector DoF | 4 | three translational, 1 rotational |

This kinematics is used, among others, in the following real robots:

* [Yaskawa MPL 800](https://www.yaskawa.eu.com/products/robots/palletizing/productdetail/product/mpl800ii_744) and [MPL500](https://www.motoman.com/en-us/products/robots/industrial-robots/packaging-palletizing/mpl-series)

### Palletizing robot with two parallelograms <a name="system_palh3"></a> 

This palletizing robot has four Cartesian DoF (three translations, one rotation about the vertical axis). The design with two parallelograms is mainly used in the medium payload range.

| 3T1R palletizer |  | Remark |
| ---     | --- | --- |
| Model name | palh3m1 | Based on the general four-bar linkage `fourbar1` |
| Model name | palh3m2 | Based on the parallelogram `fourbar2` |
| Minimal coordinates / degree of freedom | 4 |
| Number of closed loops | 2 | 2 parallelograms |
| Drives | 4 |  |
| End-effector DoF | 4 | three translational, 1 rotational |

This kinematics is used, among others, in the following real robots:

* [KUKA KR700 PA](https://www.kuka.com/de-de/produkte-leistungen/robotersysteme/industrieroboter/kr-700-pa)

### Equivalent models for palletizing robots <a name="system_palh2"></a> 

For palletizing robots without parallel guidance by parallelograms, there is a mathematical kinematic constraint between the five joint angles of the drive axes, so that the end-effector DoF remain limited to four.

This assumption also allows defining equivalent models for the more complex palletizing robots with parallelograms.

| 3T1R palletizer |  | Remark |
| ---     | --- | --- |
| Model name | palh2m1 | Direct insertion of one joint angle as dependent |
| Model name | palh2m2 | With additional joint |
| Minimal coordinates / degree of freedom | 4 |
| Number of joints | 5 or 6 | |
| Number of closed loops | 0 |  |
| Additional kinematic constraints | yes |  |
| End-effector DoF | 4 | three translational, 1 rotational (mathematically) |

These equivalent models are validated against the full models in the following test script: `test/palletizer_mdlcomp.m`

### Leg chain for hybrid PKM <a name="system_hybBK"></a> 

For PKM with leg chains that themselves consist of serial-hybrid kinematics, there are two models:

| Hybrid PKM leg chains |  | Remark |
| ---     | --- | --- |
| Model name | hybBKplanar | Planar leg chain |
| Model name | hybBKspatial | Spatial leg chain |
| Number of closed loops | 1 |  |
| Minimal coordinates / degree of freedom | 3 or 6 |  |
| End-effector DoF | 3 or 6 |  |

The leg chains are suitable for building a planar PKM (2T1R) or a spatial PKM (3T3R). Each leg chain is based on a five-bar linkage with an additional platform coupling joint. For details see [Master's thesis Brünger](#quellen).
The PKM are available as example test scripts in the robotics toolbox repository ([GitHub](https://github.com/SchapplM/robotics-toolbox), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-gruppe-robotik/matlab-robotik-toolbox)) in `examples_tests/ParRob`.

### Palletizing robot with one closed loop and prismatic joint <a name="system_palh4"></a> 

This palletizing robot is taken from an example by Khalil and Bennis ([KhalilBen1995](#quellen), Fig. 4, example 1). 
This model is still unfinished and the kinematics is not yet implemented correctly.

| Palletizing robot |  | Remark |
| ---     | --- | --- |
| Model name | palh4m1 | Model still wrong |
| Number of closed loops | 1 |  |
| Minimal coordinates / degree of freedom | 5 |  |
| Drives | 5 |  |
| End-effector DoF | 4 | three translational, 1 rotational (mathematically) |


### Heavy-payload robot with two closed loops <a name="system_mg10hl"></a> 

Additional closed loops improve the force transmission of the drives of a heavy-payload robot.
This model is still unfinished and the kinematics is not yet implemented correctly.

| Heavy-payload robot |  | Remark |
| ---     | --- | --- |
| Model name | mg10hl | Model still wrong |
| Minimal coordinates / degree of freedom | 6 |  |
| Number of closed loops | 2 | one four-bar linkage with revolute joints and one with a prismatic joint |
| Drives | 6 |  |
| End-effector DoF | 6 |  |

This kinematics is used in the following real robot:

* [Kawasaki MG10HL](https://robotics.kawasaki.com/de1/products/robots/extra-large-payloads/MG10HL/)

## References <a name="quellen"></a> 

* [Bejaoui2018_S749] A. Bejaoui: "Modellierung kinematischer Zwangsbedingungen für hybride serielle Roboter mit planaren Parallelmechanismen", 2018 (student thesis supervised by Moritz Schappler)
* [Brünger2019_M832] A. Brünger: "Vergleich der Leistungsmerkmale und Modellierung von parallelen Robotern mit hybriden und seriellen Beinketten", 2019 (Master's thesis supervised by Moritz Schappler)
* [KhalilBen1995] Khalil, W., Bennis, F.: Symbolic Calculation of the Base Inertial Parameters of Closed-Loop Robots, The International Journal of Robotics Research 14(2) (1995), [doi:10.1177/027836499501400202](https://doi.org/10.1177/027836499501400202)
* [SchapplerJobOrt2021] Schappler, M., Job, T.-D., Ortmaier, T.: A Maple Toolchain for Rigid Body Dynamics of Serial, Hybrid and Parallel Robots, Maple in Mathematics Education and Research (2021), [doi:10.1007/978-3-030-81698-8_23](https://doi.org/10.1007/978-3-030-81698-8_23)
  * Code: [robsynth-paper_maple2020](https://github.com/SchapplM/robsynth-paper_maple2020)
* [SchapplerLilHad2019] Schappler, M., Lilge, T., Haddadin, S.: Kinematics and Dynamics Model via Explicit Direct and Trigonometric Elimination of Kinematic Constraints, Proc. of the 15th IFToMM World Congress (2019), [doi:10.1007/978-3-030-20131-9_311](https://doi.org/10.1007/978-3-030-20131-9_311)
  * Code: [robsynth-paper_iftommwc2019_dynamics_hybridrobots](https://github.com/SchapplM/robsynth-paper_iftommwc2019_dynamics_hybridrobots)
* [Shan2019_S828] W. Shan: "Reduktion der Modellkomplexität von seriell-hybriden Palettierrobotern", 2019 (student thesis supervised by Moritz Schappler)
