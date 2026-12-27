! This file is part of xtb.
! SPDX-Identifier: LGPL-3.0-or-later
!
! xtb is free software: you can redistribute it and/or modify it under
! the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! xtb is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU Lesser General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public License
! along with xtb.  If not, see <https://www.gnu.org/licenses/>.

module test_tblite
   use testdrive, only : new_unittest, unittest_type, error_type, check_ => check, &
      & test_failed, skip_test
   use xtb_mctc_accuracy, only : wp
   use xtb_features, only : get_xtb_feature
   use xtb_tblite_calculator, only : TTBLiteCalculator, TTBLiteInput, &
      & TTBLiteSolvationInput, newTBLiteCalculator, newTBLiteWavefunction, &
      & getTBLiteFeature
   implicit none
   private

   public :: collect_tblite

   real(wp),parameter :: thr = 5.0e-8_wp, thrg = 1.0e-6_wp

contains

!> Collect all exported unit tests
subroutine collect_tblite(testsuite)
   !> Collection of tests
   type(unittest_type), allocatable, intent(out) :: testsuite(:)

   testsuite = [ &
      new_unittest("gfn1", test_gfn1), &
      new_unittest("gfn2", test_gfn2), &
      new_unittest("gfn1-mindless", test_gfn1_mindless_basic), &
      new_unittest("gfn2-mindless", test_gfn2_mindless_basic), &
      new_unittest("gfn1-mindless-gbsa", test_gfn1_mindless_gbsa), &
      new_unittest("gfn2-mindless-alpb", test_gfn2_mindless_alpb), &
      new_unittest("gfn1-mindless-gb", test_gfn1_mindless_gb), &
      new_unittest("gfn2-mindless-gbe", test_gfn2_mindless_gbe), &
      new_unittest("gfn1-mindless-ddx", test_gfn1_mindless_ddx), &
      new_unittest("gfn2-mindless-ddx", test_gfn2_mindless_ddx), &
      new_unittest("mindless-efield", test_mindless_efield), &
      new_unittest("lmo-molden", test_lmo_molden), &
      new_unittest("lmo-spinpol", test_lmo_spinpol), &
      new_unittest("lmo-no-occupied", test_lmo_no_occupied), &
      new_unittest("gfn1-pbc", test_gfn1_pbc), &
      new_unittest("gfn2-pbc", test_gfn2_pbc), &
      new_unittest("energy-breakdown-gfn2", test_energy_breakdown_gfn2), &
      new_unittest("energy-breakdown-gfn1", test_energy_breakdown_gfn1), &
      new_unittest("energy-breakdown-interactions", test_energy_breakdown_interactions), &
      new_unittest("reject-native-pbc", test_reject_native_pbc) &
      ]

end subroutine collect_tblite

subroutine test_gfn2(error)
   use xtb_type_options
   use xtb_type_molecule
   use xtb_type_restart
   use xtb_type_param
   use xtb_type_data
   use xtb_type_environment

   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: nat = 7
   integer, parameter :: at(nat) = [6,6,6,1,1,1,1]
   real(wp),parameter :: xyz(3,nat) = reshape(&
      &[0.00000000000000_wp, 0.00000000000000_wp,-1.79755622305860_wp, &
      & 0.00000000000000_wp, 0.00000000000000_wp, 0.95338756106749_wp, &
      & 0.00000000000000_wp, 0.00000000000000_wp, 3.22281255790261_wp, &
      &-0.96412815539807_wp,-1.66991895015711_wp,-2.53624948351102_wp, &
      &-0.96412815539807_wp, 1.66991895015711_wp,-2.53624948351102_wp, &
      & 1.92825631079613_wp, 0.00000000000000_wp,-2.53624948351102_wp, &
      & 0.00000000000000_wp, 0.00000000000000_wp, 5.23010455462158_wp], shape(xyz))
   type(scc_options),parameter :: opt = scc_options( &
      &  prlevel = 2, maxiter = 30, acc = 1.0_wp, etemp = 300.0_wp, grad = .true.,&
      &  solvent = "none")

   type(TMolecule)    :: mol
   type(TRestart) :: chk
   type(TEnvironment) :: env
   type(scc_results) :: res
   type(TTBLiteCalculator) :: calc

   real(wp) :: energy, sigma(3, 3)
   real(wp) :: hl_gap
   real(wp),allocatable :: gradient(:,:)

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   ! setup the environment variables
   call init(env)

   call init(mol, at, xyz)

   allocate(gradient(3,mol%n))
   energy = 0.0_wp
   gradient = 0.0_wp

   call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn2"))
   call newTBLiteWavefunction(env, mol, calc, chk)

   call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
      & hl_gap, res)
   call check_(error, energy,-8.3824793849585_wp, thr=thr)
   call check_(error, norm2(gradient),0.11544410028854E-01_wp, thr=thrg)
end subroutine test_gfn2


subroutine test_gfn1(error)

   use xtb_type_options
   use xtb_type_molecule
   use xtb_type_param
   use xtb_type_data
   use xtb_type_restart
   use xtb_type_environment

   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: nat = 7
   integer, parameter :: at(nat) = [6,6,6,1,1,1,1]
   real(wp),parameter :: xyz(3,nat) = reshape(&
      &[0.00000000000000_wp, 0.00000000000000_wp, 0.00000000000000_wp, &
      & 0.00000000000000_wp, 0.00000000000000_wp,-2.45883087071663_wp, &
      & 0.00000000000000_wp, 0.00000000000000_wp, 2.45883087071663_wp, &
      &-1.23873299308709_wp,-1.23873299308709_wp,-3.52402313872811_wp, &
      & 1.23873299308709_wp, 1.23873299308709_wp,-3.52402313872811_wp, &
      &-1.23873299308709_wp, 1.23873299308709_wp, 3.52402313872811_wp, &
      & 1.23873299308709_wp,-1.23873299308709_wp, 3.52402313872811_wp], shape(xyz))
   type(scc_options),parameter :: opt = scc_options( &
      &  prlevel = 2, maxiter = 30, acc = 1.0_wp, etemp = 300.0_wp, grad = .true. )

   type(TMolecule)    :: mol
   type(TEnvironment) :: env
   type(TRestart) :: chk
   type(scc_results) :: res
   type(TTBLiteCalculator) :: calc

   real(wp) :: energy, sigma(3, 3)
   real(wp) :: hl_gap
   real(wp),allocatable :: gradient(:,:)

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   ! setup the environment variables
   call init(env)

   call init(mol, at, xyz)

   allocate(gradient(3,mol%n))
   energy = 0.0_wp
   gradient = 0.0_wp

   call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn1"))
   call newTBLiteWavefunction(env, mol, calc, chk)

   call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
      & hl_gap, res)

   call check_(error, energy,-8.4156335928615_wp, thr=thr)
   call check_(error, norm2(gradient),0.95790240549503E-02_wp, thr=thrg)

end subroutine test_gfn1


subroutine test_gfn2_mindless_basic(error)
   use xtb_mctc_accuracy, only : wp
   use xtb_test_molstock, only : getMolecule

   use xtb_type_molecule
   use xtb_type_param
   use xtb_type_pcem
   use xtb_type_data, only : scc_results
   use xtb_type_environment, only : TEnvironment, init
   use xtb_type_restart, only : TRestart

   type(error_type), allocatable, intent(out) :: error

   type(TEnvironment) :: env
   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TTBLiteCalculator) :: calc
   type(scc_results) :: res

   integer :: iMol
   logical :: exitRun
   real(wp) :: energy, hl_gap, sigma(3, 3)
   real(wp), allocatable :: gradient(:, :)

   character(len=*), parameter :: mindless(10) = [&
      & "mindless01", "mindless02", "mindless03", "mindless04", "mindless05", &
      & "mindless06", "mindless07", "mindless08", "mindless09", "mindless10"]
   real(wp), parameter :: ref_energies(10) = &
      &[-30.348902328339_wp, -24.069929673504_wp, -23.718708414840_wp, &
      & -22.751497890244_wp, -27.735987617741_wp, -18.559531652263_wp, &
      & -33.423246445911_wp, -29.982410709899_wp, -20.549458882257_wp, &
      & -25.648093031152_wp]
   real(wp), parameter :: ref_gnorms(10) = &
      &[0.06081938165963_wp, 0.05480379303387_wp, 0.04179957306749_wp, &
      & 0.06932568214054_wp, 0.05133081215262_wp, 0.05897000784363_wp, &
      & 0.04600837003153_wp, 0.06088718433105_wp, 0.05314451272641_wp, &
      & 0.04588800056975_wp]

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   do iMol = 2, 10, 2

      call getMolecule(mol, mindless(iMol))

      if (allocated(gradient)) deallocate(gradient)
      allocate(gradient(3, len(mol)))

      call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn2", accuracy=0.01_wp))
      call newTBLiteWavefunction(env, mol, calc, chk)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
         & hl_gap, res)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call check_(error, energy, ref_energies(iMol), thr=thr)
      call check_(error, norm2(gradient), ref_gnorms(iMol), thr=thrg)

   end do

end subroutine test_gfn2_mindless_basic


subroutine test_gfn1_mindless_basic(error)
   use xtb_test_molstock, only : getMolecule

   use xtb_type_molecule
   use xtb_type_param
   use xtb_type_pcem
   use xtb_type_data, only : scc_results
   use xtb_type_environment, only : TEnvironment, init
   use xtb_type_restart, only : TRestart

   use xtb_xtb_calculator, only : TxTBCalculator, newXTBCalculator, newWavefunction

   type(error_type), allocatable, intent(out) :: error

   type(TEnvironment) :: env
   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TTBLiteCalculator) :: calc
   type(scc_results) :: res

   integer :: iMol
   logical :: exitRun
   real(wp) :: energy, hl_gap, sigma(3, 3)
   real(wp), allocatable :: gradient(:, :)

   character(len=*), parameter :: mindless(10) = [&
      & "mindless01", "mindless02", "mindless03", "mindless04", "mindless05", &
      & "mindless06", "mindless07", "mindless08", "mindless09", "mindless10"]
   real(wp), parameter :: ref_energies(10) = &
      &[-33.040345115781_wp, -26.858637903042_wp, -25.818131309454_wp, &
      & -24.896623137384_wp, -29.038403271958_wp, -20.596982576505_wp, &
      & -35.754243825064_wp, -33.088749111514_wp, -21.414820173177_wp, &
      & -26.650774569501_wp]
   real(wp), parameter :: ref_gnorms(10) = &
      &[0.049510570012608_wp, 0.062164747776809_wp, 0.050970566397999_wp, &
      & 0.089329574492273_wp, 0.049188966613709_wp, 0.059353966643586_wp, &
      & 0.063932340268411_wp, 0.059154281017514_wp, 0.043307764220264_wp, &
      & 0.043009324840974_wp]
   real(wp), parameter :: ref_hlgaps(10) = &
      &[3.4192955977944_wp, 1.6702606935679_wp, 2.4899512662496_wp, &
      & 1.6706475895573_wp, 2.4613135820079_wp, 3.9778639201986_wp, &
      & 2.5370073793248_wp, 1.3590765655343_wp, 4.0816037280637_wp, &
      & 1.3640455036507_wp]

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   do iMol = 1, 10

      call getMolecule(mol, mindless(iMol))

      if (allocated(gradient)) deallocate(gradient)
      allocate(gradient(3, len(mol)))

      call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn1", accuracy=0.01_wp))
      call newTBLiteWavefunction(env, mol, calc, chk)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
         & hl_gap, res)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call check_(error, energy, ref_energies(iMol), thr=thr)
      call check_(error, norm2(gradient), ref_gnorms(iMol), thr=thr)
      call check_(error, hl_gap, ref_hlgaps(iMol), thr=thr)

   end do

end subroutine test_gfn1_mindless_basic


subroutine test_gfn1_mindless_gbsa(error)
   use xtb_mctc_accuracy, only : wp
   use xtb_test_molstock, only : getMolecule

   use xtb_type_molecule
   use xtb_type_param
   use xtb_type_pcem
   use xtb_type_data, only : scc_results
   use xtb_type_environment, only : TEnvironment, init
   use xtb_type_restart, only : TRestart

   type(error_type), allocatable, intent(out) :: error

   type(TEnvironment) :: env
   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TTBLiteCalculator) :: calc
   type(TTBLiteInput), allocatable :: input
   type(TTBLiteSolvationInput), allocatable :: solv_input
   type(scc_results) :: res

   integer :: iMol
   logical :: exitRun
   real(wp) :: energy, hl_gap, sigma(3, 3)
   real(wp), allocatable :: gradient(:, :)

   character(len=*), parameter :: mindless(3) = [&
      & "mindless01", "mindless02", "mindless03"]
   real(wp), parameter :: ref_energies(3) = [&
      & -33.070984226895_wp, -26.889972394330_wp, -25.863303060829_wp]
   real(wp), parameter :: ref_gnorms(3) = [&
      &  0.058279388856_wp, 0.063549001585_wp, 0.057213147947_wp]
   character(len=*), parameter :: solvents(3) = [&
      & "toluene", "water  ", "dmso   "]
   character(len=*), parameter :: reference_states(3) = [&
      & "reference", "gsolv    ", "bar1M    "]

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   do iMol = 1, 3

      call getMolecule(mol, mindless(iMol))

      if (allocated(gradient)) deallocate(gradient)
      allocate(gradient(3, len(mol)))

      call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn1", &
         & accuracy=0.01_wp, solvation=TTBLiteSolvationInput(solvation_model="gbsa", &
         & solvent=solvents(iMol), reference_state=reference_states(iMol))))
      call newTBLiteWavefunction(env, mol, calc, chk)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
         & hl_gap, res)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call check_(error, energy, ref_energies(iMol), thr=thr)
      call check_(error, norm2(gradient), ref_gnorms(iMol), thr=thrg)

   end do

end subroutine test_gfn1_mindless_gbsa


subroutine test_gfn2_mindless_alpb(error)
   use xtb_mctc_accuracy, only : wp
   use xtb_test_molstock, only : getMolecule

   use xtb_type_molecule
   use xtb_type_param
   use xtb_type_pcem
   use xtb_type_data, only : scc_results
   use xtb_type_environment, only : TEnvironment, init
   use xtb_type_restart, only : TRestart

   type(error_type), allocatable, intent(out) :: error

   type(TEnvironment) :: env
   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TTBLiteCalculator) :: calc
   type(TTBLiteInput), allocatable :: input
   type(TTBLiteSolvationInput), allocatable :: solv_input
   type(scc_results) :: res

   integer :: iMol
   logical :: exitRun
   real(wp) :: energy, hl_gap, sigma(3, 3)
   real(wp), allocatable :: gradient(:, :)

   character(len=*), parameter :: mindless(3) = [&
      & "mindless01", "mindless02", "mindless03"]
   real(wp), parameter :: ref_energies(3) = [&
      & -30.371666860420_wp, -24.097540618377_wp, -23.753741199115_wp]
   real(wp), parameter :: ref_gnorms(3) = [&
      &  0.059251596681_wp, 0.058330311868_wp, 0.038985706183_wp]
   character(len=*), parameter :: solvents(3) = [&
      & "toluene", "water  ", "dioxane"]
   character(len=*), parameter :: reference_states(3) = [&
      & "reference", "gsolv    ", "bar1M    "]
   character(len=*), parameter :: kernels(3) = [&
      & "p16  ", "p16  ", "still"]

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   do iMol = 1, 3

      call getMolecule(mol, mindless(iMol))

      if (allocated(gradient)) deallocate(gradient)
      allocate(gradient(3, len(mol)))

      call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn2", &
         & accuracy=0.01_wp, solvation=TTBLiteSolvationInput(solvation_model="alpb", &
         & solvent=solvents(iMol), reference_state=reference_states(iMol), &
         & kernel=kernels(iMol))))
      call newTBLiteWavefunction(env, mol, calc, chk)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
         & hl_gap, res)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call check_(error, energy, ref_energies(iMol), thr=thr)
      call check_(error, norm2(gradient), ref_gnorms(iMol), thr=thrg)

   end do

end subroutine test_gfn2_mindless_alpb


subroutine test_gfn1_mindless_gb(error)
   use xtb_mctc_accuracy, only : wp
   use xtb_test_molstock, only : getMolecule

   use xtb_type_molecule
   use xtb_type_param
   use xtb_type_pcem
   use xtb_type_data, only : scc_results
   use xtb_type_environment, only : TEnvironment, init
   use xtb_type_restart, only : TRestart

   type(error_type), allocatable, intent(out) :: error

   type(TEnvironment) :: env
   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TTBLiteCalculator) :: calc
   type(TTBLiteInput), allocatable :: input
   type(TTBLiteSolvationInput), allocatable :: solv_input
   type(scc_results) :: res

   integer :: iMol
   logical :: exitRun
   real(wp) :: energy, hl_gap, sigma(3, 3)
   real(wp), allocatable :: gradient(:, :)

   character(len=*), parameter :: mindless(3) = [&
      & "mindless01", "mindless02", "mindless03"]
   real(wp), parameter :: ref_energies(3) = [&
      & -33.062299321363_wp, -26.867001198379_wp, -25.838407153268_wp]
   real(wp), parameter :: ref_gnorms(3) = [&
      &  0.050201466232_wp, 0.061145997232_wp, 0.052607750696_wp]
   character(len=*), parameter :: solvents(3) = [&
      & "12.0 ", "water", "dmso "]

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   do iMol = 1, 3

      call getMolecule(mol, mindless(iMol))

      if (allocated(gradient)) deallocate(gradient)
      allocate(gradient(3, len(mol)))

      call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn1", &
         & accuracy=0.01_wp, solvation=TTBLiteSolvationInput(solvation_model="gb", &
         & solvent=solvents(iMol))))
      call newTBLiteWavefunction(env, mol, calc, chk)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
         & hl_gap, res)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call check_(error, energy, ref_energies(iMol), thr=thr)
      call check_(error, norm2(gradient), ref_gnorms(iMol), thr=thrg)

   end do

end subroutine test_gfn1_mindless_gb


subroutine test_gfn2_mindless_gbe(error)
   use xtb_mctc_accuracy, only : wp
   use xtb_test_molstock, only : getMolecule

   use xtb_type_molecule
   use xtb_type_param
   use xtb_type_pcem
   use xtb_type_data, only : scc_results
   use xtb_type_environment, only : TEnvironment, init
   use xtb_type_restart, only : TRestart

   type(error_type), allocatable, intent(out) :: error

   type(TEnvironment) :: env
   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TTBLiteCalculator) :: calc
   type(TTBLiteInput), allocatable :: input
   type(TTBLiteSolvationInput), allocatable :: solv_input
   type(scc_results) :: res

   integer :: iMol
   logical :: exitRun
   real(wp) :: energy, hl_gap, sigma(3, 3)
   real(wp), allocatable :: gradient(:, :)

   character(len=*), parameter :: mindless(3) = [&
      & "mindless01", "mindless02", "mindless03"]
   real(wp), parameter :: ref_energies(3) = [&
      & -30.374483516047_wp, -24.091569563445_wp, -23.756982080663_wp]
   real(wp), parameter :: ref_gnorms(3) = [&
      &  0.061052452620_wp, 0.057423342266_wp, 0.042255904958_wp]
   character(len=*), parameter :: solvents(3) = [&
      & "12.0 ", "water", "dmso "]

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   do iMol = 1, 3

      call getMolecule(mol, mindless(iMol))

      if (allocated(gradient)) deallocate(gradient)
      allocate(gradient(3, len(mol)))

      call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn2", &
         & accuracy=0.01_wp, solvation=TTBLiteSolvationInput(solvation_model="gbe", &
         & solvent=solvents(iMol))))
      call newTBLiteWavefunction(env, mol, calc, chk)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
         & hl_gap, res)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call check_(error, energy, ref_energies(iMol), thr=thr)
      call check_(error, norm2(gradient), ref_gnorms(iMol), thr=thrg)

   end do

end subroutine test_gfn2_mindless_gbe


subroutine test_gfn1_mindless_ddx(error)
   use xtb_mctc_accuracy, only : wp
   use xtb_test_molstock, only : getMolecule

   use xtb_type_molecule
   use xtb_type_param
   use xtb_type_pcem
   use xtb_type_data, only : scc_results
   use xtb_type_environment, only : TEnvironment, init
   use xtb_type_restart, only : TRestart

   type(error_type), allocatable, intent(out) :: error

   type(TEnvironment) :: env
   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TTBLiteCalculator) :: calc
   type(TTBLiteInput), allocatable :: input
   type(TTBLiteSolvationInput), allocatable :: solv_input
   type(scc_results) :: res

   integer :: iMol
   logical :: exitRun, ddx_available
   real(wp) :: energy, hl_gap, sigma(3, 3)
   real(wp), allocatable :: gradient(:, :)

   character(len=*), parameter :: mindless(3) = [&
      & "mindless01", "mindless02", "mindless03"]
   character(len=*), parameter :: solv_model(3) = [&
      & "cosmo", "cpcm ", "pcm  "]
   ! References use ddX v1.0.2 with lmax=6 and switching=1.
   real(wp), parameter :: ref_energies(3) = [&
      & -33.075720271033_wp, -26.878402440179_wp, -25.840886464606_wp]
   real(wp), parameter :: ref_gnorms(3) = [&
      &  0.053818646136_wp, 0.060824425986_wp, 0.052764104511_wp]
   character(len=*), parameter :: solvents(3) = [&
      & "12.0 ", "water", "dmso "]

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   call getTBLiteFeature(env, 'ddx', ddx_available)
   if (.not.ddx_available) then
      call skip_test(error, "xtb not compiled with tblite ddx support")
      return
   end if

   do iMol = 1, 3

      call getMolecule(mol, mindless(iMol))

      if (allocated(gradient)) deallocate(gradient)
      allocate(gradient(3, len(mol)))

      call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn1", &
         & accuracy=0.01_wp, solvation=TTBLiteSolvationInput( &
         & solvation_model=trim(solv_model(iMol)), solvent=solvents(iMol))))
      call newTBLiteWavefunction(env, mol, calc, chk)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
         & hl_gap, res)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call check_(error, energy, ref_energies(iMol), thr=thr)
      call check_(error, norm2(gradient), ref_gnorms(iMol), thr=thrg)

   end do

end subroutine test_gfn1_mindless_ddx


subroutine test_gfn2_mindless_ddx(error)
   use xtb_mctc_accuracy, only : wp
   use xtb_test_molstock, only : getMolecule

   use xtb_type_molecule
   use xtb_type_param
   use xtb_type_pcem
   use xtb_type_data, only : scc_results
   use xtb_type_environment, only : TEnvironment, init
   use xtb_type_restart, only : TRestart

   type(error_type), allocatable, intent(out) :: error

   type(TEnvironment) :: env
   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TTBLiteCalculator) :: calc
   type(TTBLiteInput), allocatable :: input
   type(TTBLiteSolvationInput), allocatable :: solv_input
   type(scc_results) :: res

   integer :: iMol
   logical :: exitRun, ddx_available
   real(wp) :: energy, hl_gap, sigma(3, 3)
   real(wp), allocatable :: gradient(:, :)

   character(len=*), parameter :: mindless(3) = [&
      & "mindless01", "mindless02", "mindless03"]
   character(len=*), parameter :: solv_model(3) = [&
      & "cosmo", "cpcm ", "pcm  "]
   ! References use ddX v1.0.2 with lmax=6 and switching=1.
   real(wp), parameter :: ref_energies(3) = [&
      & -30.389981765099_wp, -24.114459414282_wp, -23.769434437075_wp]
   real(wp), parameter :: ref_gnorms(3) = [&
      &  0.065627988532_wp, 0.066556520743_wp, 0.050564981545_wp]
   character(len=*), parameter :: solvents(3) = [&
      & "12.0 ", "water", "dmso "]

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   call getTBLiteFeature(env, 'ddx', ddx_available)
   if (.not.ddx_available) then
      call skip_test(error, "xtb not compiled with tblite ddx support")
      return
   end if

   do iMol = 1, 3

      call getMolecule(mol, mindless(iMol))

      if (allocated(gradient)) deallocate(gradient)
      allocate(gradient(3, len(mol)))

      call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn2", &
         & accuracy=0.01_wp, solvation=TTBLiteSolvationInput( &
         & solvation_model=trim(solv_model(iMol)), solvent=solvents(iMol))))
      call newTBLiteWavefunction(env, mol, calc, chk)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
         & hl_gap, res)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call check_(error, energy, ref_energies(iMol), thr=thr)
      call check_(error, norm2(gradient), ref_gnorms(iMol), thr=thrg)

   end do

end subroutine test_gfn2_mindless_ddx


subroutine test_mindless_efield(error)
   use xtb_mctc_accuracy, only : wp
   use xtb_test_molstock, only : getMolecule

   use xtb_type_molecule
   use xtb_type_param
   use xtb_type_pcem
   use xtb_type_data, only : scc_results
   use xtb_type_environment, only : TEnvironment, init
   use xtb_type_restart, only : TRestart

   type(error_type), allocatable, intent(out) :: error

   type(TEnvironment) :: env
   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TTBLiteCalculator) :: calc
   type(TTBLiteInput), allocatable :: input
   type(TTBLiteSolvationInput), allocatable :: solv_input
   type(scc_results) :: res

   integer :: iMol
   logical :: exitRun
   real(wp) :: energy, hl_gap, sigma(3, 3)
   real(wp), allocatable :: gradient(:, :)

   character(len=*), parameter :: method(2) = [&
      & "gfn1", "gfn2"]
   character(len=*), parameter :: mindless(2) = [&
      & "mindless01", "mindless02"]
   real(wp), parameter :: ref_energies(2) = [&
      & -33.021306346085_wp, -24.079954040112_wp]
   real(wp), parameter :: ref_gnorms(2) = [&
      &  0.067555026228_wp, 0.062728835019_wp]

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   do iMol = 1, 2

      call getMolecule(mol, mindless(iMol))

      if (allocated(gradient)) deallocate(gradient)
      allocate(gradient(3, len(mol)))

      call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method=method(iMol), &
         & accuracy=0.01_wp, efield=(/0.1_wp, 0.2_wp, 0.5_wp/)))
      call newTBLiteWavefunction(env, mol, calc, chk)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
         & hl_gap, res)

      call env%check(exitRun)
      call check_(error, .not.exitRun)
      if (exitRun) exit

      call check_(error, energy, ref_energies(iMol), thr=thr)
      call check_(error, norm2(gradient), ref_gnorms(iMol), thr=thrg)

   end do

end subroutine test_mindless_efield


!> Check tagged molden file writing for localized orbitals with tblite
subroutine test_lmo_molden(error)
   use xtb_type_molecule
   use xtb_type_restart
   use xtb_type_data
   use xtb_type_environment
   use xtb_setparam, only : set
   use xtb_propertyoutput, only : tblite_property

   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: nat = 7
   integer, parameter :: at(nat) = [6,6,6,1,1,1,1]
   real(wp),parameter :: xyz(3,nat) = reshape(&
      &[0.00000000000000_wp, 0.00000000000000_wp,-1.79755622305860_wp, &
      & 0.00000000000000_wp, 0.00000000000000_wp, 0.95338756106749_wp, &
      & 0.00000000000000_wp, 0.00000000000000_wp, 3.22281255790261_wp, &
      &-0.96412815539807_wp,-1.66991895015711_wp,-2.53624948351102_wp, &
      &-0.96412815539807_wp, 1.66991895015711_wp,-2.53624948351102_wp, &
      & 1.92825631079613_wp, 0.00000000000000_wp,-2.53624948351102_wp, &
      & 0.00000000000000_wp, 0.00000000000000_wp, 5.23010455462158_wp], shape(xyz))

   type(TMolecule)    :: mol
   type(TRestart) :: chk
   type(TEnvironment) :: env
   type(scc_results) :: res
   type(TTBLiteCalculator) :: calc

   real(wp) :: energy, sigma(3, 3)
   real(wp) :: hl_gap
   real(wp),allocatable :: gradient(:,:)
   logical :: pr_lmo_save, pr_molden_save, pr_charges_save, pr_wiberg_save
   logical :: exist_molden, exist_molden_lmo, differ
   integer :: unit1, unit2, stat1, stat2
   character(len=1024) :: line1, line2
   logical :: in_mo1, in_mo2

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   call init(mol, at, xyz)

   allocate(gradient(3,mol%n))
   energy = 0.0_wp
   gradient = 0.0_wp

   call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn2"))
   call newTBLiteWavefunction(env, mol, calc, chk)

   ! Mirror '--lmo --molden' on the command line
   pr_lmo_save = set%pr_lmo
   pr_molden_save = set%pr_molden_input
   pr_charges_save = set%pr_charges
   pr_wiberg_save = set%pr_wiberg
   set%pr_lmo = .true.
   set%pr_molden_input = .true.
   set%pr_charges = .false.
   set%pr_wiberg = .false.

   call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
      & hl_gap, res)

   ! Write the Molden file(s), just like the full CLI run does after the
   ! singlepoint has finished
   call tblite_property(6, env, chk, calc, mol, res)

   set%pr_lmo = pr_lmo_save
   set%pr_molden_input = pr_molden_save
   set%pr_charges = pr_charges_save
   set%pr_wiberg = pr_wiberg_save

   ! The canonical and localized-MO Molden files both get written ...
   inquire(file='molden.input', exist=exist_molden)
   inquire(file='molden-lmo.input', exist=exist_molden_lmo)
   call check_(error, exist_molden)
   if (allocated(error)) return
   call check_(error, exist_molden_lmo)
   if (allocated(error)) return

   ! ... and actually hold different (localized vs. canonical) coefficients
   differ = .false.
   in_mo1 = .false.
   in_mo2 = .false.
   open(newunit=unit1, file='molden.input', status='old', action='read')
   open(newunit=unit2, file='molden-lmo.input', status='old', action='read')
   do
      ! Next coefficient line of the canonical file
      do
         read(unit1, '(a)', iostat=stat1) line1
         if (stat1 /= 0) exit
         if (index(line1, '[MO]') == 1) then
            in_mo1 = .true.
            cycle
         end if
         if (in_mo1 .and. .not.any(line1(1:4) == ['Sym=', 'Ene=', 'Spin', 'Occu'])) exit
      end do
      ! Next coefficient line of the localized file
      do
         read(unit2, '(a)', iostat=stat2) line2
         if (stat2 /= 0) exit
         if (index(line2, '[MO]') == 1) then
            in_mo2 = .true.
            cycle
         end if
         if (in_mo2 .and. .not.any(line2(1:4) == ['Sym=', 'Ene=', 'Spin', 'Occu'])) exit
      end do
      if (stat1 /= 0 .or. stat2 /= 0) then
         if (stat1 /= stat2) differ = .true.
         exit
      end if
      if (line1 /= line2) then
         differ = .true.
         exit
      end if
   end do
   close(unit1)
   close(unit2)
   call check_(error, differ)
   if (allocated(error)) return

   call delete_file('molden.input')
   call delete_file('molden-lmo.input')
   call delete_file('xtblmoinfo')
   call delete_file('lmocent.coord')
   call delete_file('coordprot.0')
   call delete_file('xtbscreen.xyz')

end subroutine test_lmo_molden


!> Check that a spin-polarized calculation skips the xTB-IFF LMO classification
!> of the localized orbitals but writes both spin channels to the Molden file
subroutine test_lmo_spinpol(error)
   use xtb_type_molecule
   use xtb_type_restart
   use xtb_type_data
   use xtb_type_environment
   use xtb_setparam, only : set
   use xtb_propertyoutput, only : tblite_property

   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: nat = 2
   integer, parameter :: at(nat) = [8, 1]
   real(wp), parameter :: xyz(3, nat) = reshape([&
      & 0.00000000000000_wp, 0.00000000000000_wp, 0.00000000000000_wp, &
      & 0.00000000000000_wp, 0.00000000000000_wp, 1.83303265000000_wp], &
      & shape(xyz))

   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TEnvironment) :: env
   type(scc_results) :: res
   type(TTBLiteCalculator) :: calc

   real(wp) :: energy, sigma(3, 3), hl_gap
   real(wp), allocatable :: gradient(:, :)
   logical :: pr_lmo_save, pr_molden_save, pr_charges_save, pr_wiberg_save
   logical :: exitRun, exist_lmoinfo
   logical :: exist_molden_lmo
   integer :: unit, stat, nalpha, nbeta
   character(len=1024) :: line

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   call init(mol, at, xyz, uhf=1)

   allocate(gradient(3, mol%n))
   energy = 0.0_wp
   gradient = 0.0_wp

   call newTBLiteCalculator(env, mol, calc, &
      & TTBLiteInput(method="gfn2", spin_polarized=.true.))
   call newTBLiteWavefunction(env, mol, calc, chk)

   ! Remove LMO info of previous tests
   call delete_file('xtblmoinfo')

   ! Mirror '--lmo --molden' on the command line
   pr_lmo_save = set%pr_lmo
   pr_molden_save = set%pr_molden_input
   pr_charges_save = set%pr_charges
   pr_wiberg_save = set%pr_wiberg
   set%pr_lmo = .true.
   set%pr_molden_input = .true.
   set%pr_charges = .false.
   set%pr_wiberg = .false.

   call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
      & hl_gap, res)
   call tblite_property(6, env, chk, calc, mol, res)

   set%pr_lmo = pr_lmo_save
   set%pr_molden_input = pr_molden_save
   set%pr_charges = pr_charges_save
   set%pr_wiberg = pr_wiberg_save

   ! Skipping the classification only issues a warning
   call env%check(exitRun)
   call check_(error, .not.exitRun)
   if (allocated(error)) return

   ! No xTB-IFF classification for a spin-polarized wavefunction
   call check_(error, .not.allocated(res%iff_results), &
      & "xTB-IFF results present for a spin-polarized wavefunction")
   if (allocated(error)) return
   inquire(file='xtblmoinfo', exist=exist_lmoinfo)
   call check_(error, .not.exist_lmoinfo, &
      & "LMO info written for a spin-polarized wavefunction")
   if (allocated(error)) return

   ! Localized orbitals of both spin channels are written to the Molden file
   inquire(file='molden-lmo.input', exist=exist_molden_lmo)
   call check_(error, exist_molden_lmo)
   if (allocated(error)) return
   nalpha = 0
   nbeta = 0
   open(newunit=unit, file='molden-lmo.input', status='old', action='read')
   do
      read(unit, '(a)', iostat=stat) line
      if (stat /= 0) exit
      if (index(line, 'Alpha') > 0) nalpha = nalpha + 1
      if (index(line, 'Beta') > 0) nbeta = nbeta + 1
   end do
   close(unit)
   call check_(error, nalpha > 0 .and. nbeta == nalpha, &
      & "Localized orbitals of both spin channels expected in Molden file")
   if (allocated(error)) return

   call delete_file('molden.input')
   call delete_file('molden-lmo.input')

end subroutine test_lmo_spinpol


!> Check that the xTB-IFF data is stored for a system without occupied
!> orbitals, like a sodium cation
subroutine test_lmo_no_occupied(error)
   use xtb_type_molecule
   use xtb_type_restart
   use xtb_type_data
   use xtb_type_environment
   use xtb_setparam, only : set

   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: nat = 1
   integer, parameter :: at(nat) = [11]
   real(wp), parameter :: xyz(3, nat) = 0.0_wp

   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TEnvironment) :: env
   type(scc_results) :: res
   type(TTBLiteCalculator) :: calc

   real(wp) :: energy, sigma(3, 3), hl_gap
   real(wp), allocatable :: gradient(:, :)
   logical :: pr_lmo_save, verbose_save, silent_save, exitRun

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   call init(mol, at, xyz, chrg=1.0_wp)

   allocate(gradient(3, mol%n))
   energy = 0.0_wp
   gradient = 0.0_wp

   call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn2"))
   call newTBLiteWavefunction(env, mol, calc, chk)

   ! Mirror '--lmo --verbose' on the command line
   pr_lmo_save = set%pr_lmo
   verbose_save = set%verbose
   silent_save = set%silent
   set%pr_lmo = .true.
   set%verbose = .true.
   set%silent = .false.

   call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
      & hl_gap, res)

   set%pr_lmo = pr_lmo_save
   set%verbose = verbose_save
   set%silent = silent_save

   call delete_file('xtblmoinfo')
   call delete_file('lmocent.coord')
   call delete_file('xtbscreen.xyz')

   call env%check(exitRun)
   call check_(error, .not.exitRun)
   if (allocated(error)) return

   ! Molecular data is stored even without localized orbitals
   call check_(error, allocated(res%iff_results))
   if (allocated(error)) return
   call check_(error, res%iff_results%nlmo, 0)
   if (allocated(error)) return
   call check_(error, res%iff_results%at(1), 11)
   if (allocated(error)) return
   call check_(error, res%iff_results%q(1), 1.0_wp, thr=thr)
   if (allocated(error)) return
   ! Non-existing HOMO is placed at an unrealistically low energy
   call check_(error, res%iff_results%ehomo < -999.0_wp, &
      & "Placeholder energy expected for the non-existing HOMO")
   if (allocated(error)) return

end subroutine test_lmo_no_occupied


subroutine setup_ammonia_pbc(mol)
   use xtb_mctc_convert, only : aatoau
   use xtb_type_molecule, only : TMolecule, init
   type(TMolecule), intent(out) :: mol

   integer, parameter :: nat = 16
   integer, parameter :: at(nat) = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 7, 7, 7, 7]
   real(wp), parameter :: lattice_aa(3, 3) = reshape([ &
      & 5.0133599999999996_wp, 0.0_wp, 0.0_wp, &
      & 0.0_wp, 5.0133599999999996_wp, 0.0_wp, &
      & 0.0_wp, 0.0_wp, 5.0133599999999996_wp], [3, 3])
   real(wp), parameter :: xyz_aa(3, nat) = reshape([ &
      & 2.1985588943999996_wp, 1.7639005823999998_wp, 0.8801454815999999_wp, &
      & 1.7639005823999998_wp, 0.8801454815999999_wp, 2.1985588943999996_wp, &
      & 0.8801454815999999_wp, 2.1985588943999996_wp, 1.7639005823999998_wp, &
      & 4.8411510839999998_wp, 1.6194155471999998_wp, 4.9398140088000000_wp, &
      & 4.3563090384000001_wp, 2.4998116967999997_wp, 3.6324801215999996_wp, &
      & 3.5195792543999995_wp, 1.1535741359999998_wp, 4.0840334567999994_wp, &
      & 4.0840334567999994_wp, 3.5195792543999995_wp, 1.1535741359999998_wp, &
      & 4.9398140088000000_wp, 4.8411510839999998_wp, 1.6194155471999998_wp, &
      & 3.6324801215999996_wp, 4.3563090384000001_wp, 2.4998116967999997_wp, &
      & 2.4998116967999997_wp, 3.6324801215999996_wp, 4.3563090384000001_wp, &
      & 1.1535741359999998_wp, 4.0840334567999994_wp, 3.5195792543999995_wp, &
      & 1.6194155471999998_wp, 4.9398140088000000_wp, 4.8411510839999998_wp, &
      & 1.3746131783999997_wp, 1.3746131783999997_wp, 1.3746131783999997_wp, &
      & 3.9981545999999994_wp, 1.9910559239999999_wp, 4.4636450759999997_wp, &
      & 4.4636450759999997_wp, 3.9981545999999994_wp, 1.9910559239999999_wp, &
      & 1.9910559239999999_wp, 4.4636450759999997_wp, 3.9981545999999994_wp], [3, nat])

   call init(mol, at, xyz_aa * aatoau, lattice=lattice_aa * aatoau)
end subroutine setup_ammonia_pbc


subroutine test_gfn1_pbc(error)
   use xtb_type_molecule, only : TMolecule
   use xtb_type_restart, only : TRestart
   use xtb_type_data, only : scc_results
   use xtb_type_environment, only : TEnvironment, init

   type(error_type), allocatable, intent(out) :: error
   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TEnvironment) :: env
   type(scc_results) :: res
   type(TTBLiteCalculator) :: calc
   real(wp) :: energy, sigma(3, 3), hl_gap
   real(wp), allocatable :: gradient(:, :)
   logical :: exitRun

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   call setup_ammonia_pbc(mol)
   allocate(gradient(3, mol%n))

   call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn1"))
   call newTBLiteWavefunction(env, mol, calc, chk)
   call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
      & hl_gap, res)

   call env%check(exitRun)
   call check_(error, .not.exitRun)
   if (allocated(error)) return

   call check_(error, energy, -19.358837703807_wp, thr=thr)
   if (allocated(error)) return
   call check_(error, res%e_elec + res%e_rep + res%e_disp + res%e_xb, energy, thr=thr)
   if (allocated(error)) return
   call check_(error, norm2(gradient), 0.081739426745_wp, thr=thrg)
   if (allocated(error)) return
   call check_(error, norm2(sigma) > 1.0e-3_wp, "Expected non-zero lattice stress tensor")
end subroutine test_gfn1_pbc


subroutine test_gfn2_pbc(error)
   use xtb_type_molecule, only : TMolecule
   use xtb_type_restart, only : TRestart
   use xtb_type_data, only : scc_results
   use xtb_type_environment, only : TEnvironment, init

   type(error_type), allocatable, intent(out) :: error
   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TEnvironment) :: env
   type(scc_results) :: res
   type(TTBLiteCalculator) :: calc
   real(wp) :: energy, sigma(3, 3), hl_gap
   real(wp), allocatable :: gradient(:, :)
   logical :: exitRun

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   call setup_ammonia_pbc(mol)
   allocate(gradient(3, mol%n))

   call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn2"))
   call newTBLiteWavefunction(env, mol, calc, chk)
   call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
      & hl_gap, res)

   call env%check(exitRun)
   call check_(error, .not.exitRun)
   if (allocated(error)) return

   call check_(error, energy, -17.727515583878_wp, thr=thr)
   if (allocated(error)) return
   call check_(error, res%e_elec + res%e_rep, energy, thr=thr)
   if (allocated(error)) return
   call check_(error, norm2(gradient), 0.058756613867_wp, thr=thrg)
   if (allocated(error)) return
   call check_(error, norm2(sigma) > 1.0e-3_wp, "Expected non-zero lattice stress tensor")
end subroutine test_gfn2_pbc


!> Compare GFN2-xTB + ALPB(water) energy breakdown against native xtb
subroutine test_energy_breakdown_gfn2(error)
   use xtb_main_setup, only : addSolvationModel
   use xtb_solv_input, only : TSolvInput
   use xtb_solv_kernel, only : gbKernel
   use xtb_solv_state, only : solutionState
   use xtb_test_molstock, only : getMolecule
   use xtb_type_data, only : scc_results
   use xtb_type_environment, only : TEnvironment, init
   use xtb_type_molecule, only : TMolecule
   use xtb_type_restart, only : TRestart
   use xtb_xtb_calculator, only : TxTBCalculator, newXTBCalculator, newWavefunction

   type(error_type), allocatable, intent(out) :: error

   type(TEnvironment) :: env
   type(TMolecule) :: mol
   type(TRestart) :: chk_xtb, chk_tbl, chk_quiet
   type(TxTBCalculator) :: calc_xtb
   type(TTBLiteCalculator) :: calc_tbl
   type(scc_results) :: res_xtb, res_tbl, res_quiet
   real(wp) :: e_xtb, e_tbl, e_quiet, hl_gap, sigma(3, 3)
   real(wp), allocatable :: gradient(:, :)
   logical :: exitRun

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   call getMolecule(mol, "h2o")
   mol%uhf = 0
   allocate(gradient(3, mol%n))

   ! Native GFN2-xTB + ALPB(water, bar1mol)
   call newXTBCalculator(env, mol, calc_xtb, method=2)
   calc_xtb%accuracy = 0.001_wp
   call addSolvationModel(env, calc_xtb, TSolvInput(solvent="water", &
      & alpb=.true., kernel=gbKernel%p16, state=solutionState%mol1bar))
   call newWavefunction(env, mol, calc_xtb, chk_xtb)
   call calc_xtb%singlepoint(env, mol, chk_xtb, 2, .false., e_xtb, gradient, &
      & sigma, hl_gap, res_xtb)
   call env%check(exitRun)
   call check_(error, .not.exitRun)
   if (allocated(error)) return

   ! tblite GFN2-xTB + ALPB(water, bar1mol)
   call newTBLiteCalculator(env, mol, calc_tbl, TTBLiteInput(method="gfn2", &
      & accuracy=0.001_wp, solvation=TTBLiteSolvationInput( &
      & solvation_model="alpb", solvent="water", reference_state="bar1M")))
   call newTBLiteWavefunction(env, mol, calc_tbl, chk_tbl)
   call calc_tbl%singlepoint(env, mol, chk_tbl, 2, .false., e_tbl, gradient, &
      & sigma, hl_gap, res_tbl)
   call env%check(exitRun)
   call check_(error, .not.exitRun)
   if (allocated(error)) return

   call check_(error, res_tbl%e_total, res_xtb%e_total, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%e_elec, res_xtb%e_elec, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%e_es, res_xtb%e_es, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%e_aes, res_xtb%e_aes, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%e_axc, res_xtb%e_axc, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%e_disp, res_xtb%e_disp, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%e_rep, res_xtb%e_rep, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%g_solv, res_xtb%g_solv, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%g_born, res_xtb%g_born, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%g_sasa, res_xtb%g_sasa, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%g_hb, res_xtb%g_hb, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%g_shift, res_xtb%g_shift, thr=thr)
   if (allocated(error)) return

   call check_(error, res_tbl%e_elec + res_tbl%e_rep, res_tbl%e_total, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%g_born + res_tbl%g_sasa + res_tbl%g_hb &
      & + res_tbl%g_shift, res_tbl%g_solv, thr=thr)
   if (allocated(error)) return
   call check_(error, sum(chk_tbl%wfn%focc), sum(chk_xtb%wfn%focc), thr=thr)
   if (allocated(error)) return
   call check_(error, maxval(abs(chk_tbl%wfn%focc - chk_xtb%wfn%focc)) < thr, &
      & "Orbital occupations must match native xtb")
   if (allocated(error)) return

   ! At printlevel=0, energy post-processing is skipped to avoid overhead in loops
   call newTBLiteWavefunction(env, mol, calc_tbl, chk_quiet)
   call calc_tbl%singlepoint(env, mol, chk_quiet, 0, .false., e_quiet, gradient, &
      & sigma, hl_gap, res_quiet)
   call check_(error, e_quiet, e_tbl, thr=thr)
   if (allocated(error)) return
   call check_(error, res_quiet%e_rep, 0.0_wp, thr=thr)
end subroutine test_energy_breakdown_gfn2


!> Compare GFN1-xTB + GBSA(water) energy breakdown against native xtb
subroutine test_energy_breakdown_gfn1(error)
   use xtb_main_setup, only : addSolvationModel
   use xtb_solv_input, only : TSolvInput
   use xtb_solv_kernel, only : gbKernel
   use xtb_solv_state, only : solutionState
   use xtb_test_molstock, only : getMolecule
   use xtb_type_data, only : scc_results
   use xtb_type_environment, only : TEnvironment, init
   use xtb_type_molecule, only : TMolecule
   use xtb_type_restart, only : TRestart
   use xtb_xtb_calculator, only : TxTBCalculator, newXTBCalculator, newWavefunction

   type(error_type), allocatable, intent(out) :: error

   type(TEnvironment) :: env
   type(TMolecule) :: mol
   type(TRestart) :: chk_xtb, chk_tbl
   type(TxTBCalculator) :: calc_xtb
   type(TTBLiteCalculator) :: calc_tbl
   type(scc_results) :: res_xtb, res_tbl
   real(wp) :: e_xtb, e_tbl, hl_gap, sigma(3, 3)
   real(wp), allocatable :: gradient(:, :)
   logical :: exitRun

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   call getMolecule(mol, "mindless01")
   allocate(gradient(3, mol%n))

   ! Native GFN1-xTB + GBSA(water, bar1mol)
   call newXTBCalculator(env, mol, calc_xtb, method=1)
   calc_xtb%accuracy = 0.001_wp
   call addSolvationModel(env, calc_xtb, TSolvInput(solvent="water", &
      & alpb=.false., kernel=gbKernel%still, state=solutionState%mol1bar))
   call newWavefunction(env, mol, calc_xtb, chk_xtb)
   call calc_xtb%singlepoint(env, mol, chk_xtb, 2, .false., e_xtb, gradient, &
      & sigma, hl_gap, res_xtb)
   call env%check(exitRun)
   call check_(error, .not.exitRun)
   if (allocated(error)) return

   ! tblite GFN1-xTB + GBSA(water, bar1mol)
   call newTBLiteCalculator(env, mol, calc_tbl, TTBLiteInput(method="gfn1", &
      & accuracy=0.001_wp, solvation=TTBLiteSolvationInput( &
      & solvation_model="gbsa", solvent="water", reference_state="bar1M")))
   call newTBLiteWavefunction(env, mol, calc_tbl, chk_tbl)
   call calc_tbl%singlepoint(env, mol, chk_tbl, 2, .false., e_tbl, gradient, &
      & sigma, hl_gap, res_tbl)
   call env%check(exitRun)
   call check_(error, .not.exitRun)
   if (allocated(error)) return

   call check_(error, res_tbl%e_total, res_xtb%e_total, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%e_elec, res_xtb%e_elec, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%e_es, res_xtb%e_es, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%e_disp, res_xtb%e_disp, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%e_rep, res_xtb%e_rep, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%e_xb, res_xtb%e_xb, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%g_solv, res_xtb%g_solv, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%g_born, res_xtb%g_born, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%g_sasa, res_xtb%g_sasa, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%g_hb, res_xtb%g_hb, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%g_shift, res_xtb%g_shift, thr=thr)
   if (allocated(error)) return

   call check_(error, res_tbl%e_elec + res_tbl%e_rep + res_tbl%e_disp &
      & + res_tbl%e_xb, res_tbl%e_total, thr=thr)
   if (allocated(error)) return
   call check_(error, res_tbl%g_born + res_tbl%g_sasa + res_tbl%g_hb &
      & + res_tbl%g_shift, res_tbl%g_solv, thr=thr)
end subroutine test_energy_breakdown_gfn1


!> Verify spin polarization, electric field, entropy, and solvation breakdown
subroutine test_energy_breakdown_interactions(error)
   use xtb_test_molstock, only : getMolecule
   use xtb_type_data, only : scc_results
   use xtb_type_environment, only : TEnvironment, init
   use xtb_type_molecule, only : TMolecule
   use xtb_type_restart, only : TRestart

   type(error_type), allocatable, intent(out) :: error

   type(TEnvironment) :: env
   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TTBLiteCalculator) :: calc
   type(scc_results) :: res
   real(wp) :: energy, hl_gap, sigma(3, 3)
   real(wp), allocatable :: gradient(:, :)
   logical :: exitRun

   if (.not.get_xtb_feature('tblite')) then
      call skip_test(error, "xtb not compiled with tblite support")
      return
   end if

   call init(env)
   call getMolecule(mol, "h2o")
   mol%chrg = 1.0_wp
   mol%uhf = 1
   allocate(gradient(3, mol%n))

   call newTBLiteCalculator(env, mol, calc, TTBLiteInput(method="gfn2", &
      & accuracy=0.001_wp, etemp=5000.0_wp, spin_polarized=.true., &
      & efield=[0.1_wp, -0.2_wp, 0.3_wp], &
      & solvation=TTBLiteSolvationInput(solvation_model="alpb", &
      & solvent="water", reference_state="bar1M")))
   call newTBLiteWavefunction(env, mol, calc, chk)
   call calc%singlepoint(env, mol, chk, 2, .false., energy, gradient, sigma, &
      & hl_gap, res)
   call env%check(exitRun)
   call check_(error, .not.exitRun)
   if (allocated(error)) return

   call check_(error, abs(res%e_spin) > thr, "Expected non-zero spin polarization energy")
   if (allocated(error)) return
   call check_(error, abs(res%e_ext) > thr, "Expected non-zero electric field energy")
   if (allocated(error)) return
   call check_(error, abs(res%g_born) > thr, "Expected non-zero electrostatic solvation")
   if (allocated(error)) return
   call check_(error, abs(res%g_sasa) > thr, "Expected non-zero SASA solvation")
   if (allocated(error)) return
   call check_(error, abs(res%g_hb) > thr, "Expected non-zero HB solvation")
   if (allocated(error)) return
   call check_(error, abs(res%g_shift) > thr, "Expected non-zero shift solvation")
   if (allocated(error)) return
   call check_(error, res%g_born + res%g_sasa + res%g_hb + res%g_shift, &
      & res%g_solv, thr=thr)
   if (allocated(error)) return
   call check_(error, res%e_elec + res%e_rep, res%e_total, thr=thr)
end subroutine test_energy_breakdown_interactions


subroutine test_reject_native_pbc(error)
   use xtb_type_molecule, only : TMolecule
   use xtb_type_environment, only : TEnvironment, init
   use xtb_type_calculator, only : TCalculator
   use xtb_main_setup, only : newCalculator
   use xtb_setparam, only : set, p_ext_xtb

   type(error_type), allocatable, intent(out) :: error
   type(TMolecule) :: mol
   type(TEnvironment) :: env
   class(TCalculator), allocatable :: calc
   logical :: exitRun
   character(len=:), allocatable :: err_msg
   integer :: mode_save, gfn_save, method

   call setup_ammonia_pbc(mol)
   mode_save = set%mode_extrun
   gfn_save = set%gfn_method

   do method = 1, 2
      call init(env)
      if (allocated(calc)) deallocate(calc)
      set%mode_extrun = p_ext_xtb
      set%gfn_method = method

      call newCalculator(env, mol, calc, "", .false., 1.0_wp)
      call env%check(exitRun)
      call check_(error, exitRun, .true.)
      if (allocated(error)) exit

      call env%getLog(err_msg)
      if (index(err_msg, "Native periodic GFN1-xTB and GFN2-xTB calculations are deprecated and unsupported") == 0) then
         call test_failed(error, "Missing native periodic GFN1/GFN2 deprecation message")
         exit
      end if
      if (index(err_msg, "--tblite") == 0) then
         call test_failed(error, "Error message does not recommend --tblite")
         exit
      end if
   end do

   set%mode_extrun = mode_save
   set%gfn_method = gfn_save
end subroutine test_reject_native_pbc

end module test_tblite
