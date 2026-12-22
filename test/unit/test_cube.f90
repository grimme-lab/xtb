! This file is part of xtb.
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

module test_cube
   use testdrive, only : new_unittest, unittest_type, error_type, check, test_failed
   use xtb_mctc_accuracy, only : wp
   use xtb_type_environment
   use xtb_type_molecule
   use xtb_type_restart
   use xtb_type_data
   use xtb_setparam, only : set
   use xtb_cube, only : cube

   use xtb_xtb_calculator, only : TxTBCalculator
   use xtb_main_setup, only : newXTBCalculator, newWavefunction
   implicit none
   private

   public :: collect_cube

contains

!> Collect all exported unit tests
subroutine collect_cube(testsuite)
   !> Collection of tests
   type(unittest_type), allocatable, intent(out) :: testsuite(:)

   testsuite = [ &
      new_unittest("density_electrons", test_density_electrons) &
      ]

end subroutine collect_cube

!> The density in the cube file must integrate to the number of valence electrons
subroutine test_density_electrons(error)
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: nat = 3
   integer, parameter :: at(nat) = [8, 1, 1]
   real(wp), parameter :: xyz(3, nat) = reshape([&
      & 0.00000000000000_wp, 0.00000000000000_wp, -0.73578586109551_wp, &
      & 1.44183152868459_wp, 0.00000000000000_wp,  0.36789293054775_wp, &
      &-1.44183152868459_wp, 0.00000000000000_wp,  0.36789293054775_wp], &
      & shape(xyz))
   character(len=*), parameter :: fname = "test_density_electrons.cub"

   type(TEnvironment) :: env
   type(TMolecule) :: mol
   type(TRestart) :: chk
   type(TxTBCalculator) :: calc
   type(scc_results) :: res
   real(wp) :: energy, egap, sigma(3, 3), gradient(3, nat)
   real(wp) :: step, pthr, boff, origin(3), vec(3, 3), dummy(4)
   real(wp), allocatable :: rho(:)
   integer :: unit, stat, i, n, npts(3)
   logical :: exitRun

   call init(env)
   call init(mol, at, xyz)
   call newXTBCalculator(env, mol, calc, method=2)
   call newWavefunction(env, mol, calc, chk)
   call calc%singlepoint(env, mol, chk, 0, .false., energy, gradient, sigma, &
      & egap, res)
   call env%check(exitRun)
   call check(error, .not.exitRun)
   if (allocated(error)) return

   step = set%cube_step
   pthr = set%cube_pthr
   boff = set%cube_boff
   set%cube_step = 0.3_wp
   set%cube_pthr = 0.0_wp
   set%cube_boff = 6.0_wp
   call cube(mol%n, calc%basis%nao, calc%basis%nbf, mol%xyz, mol%at, chk%wfn%C, &
      & chk%wfn%emo, chk%wfn%focc, fname, calc%basis)
   set%cube_step = step
   set%cube_pthr = pthr
   set%cube_boff = boff

   open(newunit=unit, file=fname, status="old", action="read")
   read(unit, *)
   read(unit, *)
   read(unit, *, iostat=stat) n, origin
   do i = 1, 3
      if (stat == 0) read(unit, *, iostat=stat) npts(i), vec(:, i)
   end do
   do i = 1, nat
      if (stat == 0) read(unit, *, iostat=stat) n, dummy
   end do
   if (stat == 0) then
      allocate(rho(product(npts)))
      read(unit, *, iostat=stat) rho
   end if
   close(unit, status="delete")
   call check(error, stat, 0)
   if (allocated(error)) return

   ! the tabulated exponential in the cube module is accurate to about 1 %
   call check(error, sum(rho)*vec(1, 1)*vec(2, 2)*vec(3, 3), 8.0_wp, thr=0.1_wp)

end subroutine test_density_electrons

end module test_cube
