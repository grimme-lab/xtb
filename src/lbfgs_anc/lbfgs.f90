! This file is part of ancopt.
! SPDX-Identifier: LGPL-3.0-or-later
!
! ancopt is free software: you can redistribute it and/or modify it under
! the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! ancopt is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU Lesser General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public License
! along with ancopt.  If not, see <https://www.gnu.org/licenses/>.

!> Limited-memory BFGS optimizer for periodic geometry relaxation
module xtb_pbc_optimizer_lbfgs
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use xtb_mctc_accuracy, only : wp
   use xtb_mctc_blas, only : mctc_dot
   use xtb_pbc_optimizer_filter_type, only : filter_type
   use xtb_type_environment, only : TEnvironment
   implicit none
   private

   public :: optimizer_type, lbfgs_optimizer, lbfgs_input, new_lbfgs_optimizer


   !> Input configuration for the limited-memory BFGS optimizer
   type :: lbfgs_input
      !> Number of curvature pairs retained in memory
      integer :: memory = 20
      !> Maximum allowed absolute displacement per coordinate (in Bohr)
      real(wp) :: max_step = 0.2_wp
   end type lbfgs_input


   !> Abstract base class for periodic optimization engines
   type, abstract :: optimizer_type
   contains
      !> Compute the next displacement vector from the current gradient
      procedure(step_i), deferred :: step
      !> Reset accumulated optimizer history
      procedure(reset_i), deferred :: reset
   end type optimizer_type


   abstract interface
      !> Compute the next displacement vector from the current gradient
      subroutine step_i(self, val, gcurr, glast, displ, tot_step)
         import :: optimizer_type, wp
         implicit none
         !> Instance of the optimizer
         class(optimizer_type), intent(inout) :: self
         !> Current objective value
         real(wp), intent(in) :: val
         !> Current gradient
         real(wp), intent(in) :: gcurr(:)
         !> Gradient at the previous accepted step
         real(wp), intent(in) :: glast(:)
         !> Displacement of the previous accepted step on entry, next step on exit
         real(wp), intent(inout) :: displ(:)
         !> Current optimization cycle
         integer, intent(in) :: tot_step
      end subroutine step_i

      !> Reset accumulated optimizer history
      subroutine reset_i(self)
         import :: optimizer_type
         implicit none
         !> Instance of the optimizer
         class(optimizer_type), intent(inout) :: self
      end subroutine reset_i
   end interface


   !> Limited-memory BFGS optimizer state
   type, extends(optimizer_type) :: lbfgs_optimizer
      !> Number of accepted curvature pairs stored so far
      integer :: iter = 0
      !> Whether a previous accepted gradient and displacement exist
      logical :: has_prev = .false.
      !> Number of optimization variables
      integer :: nvar = 0
      !> Maximum number of curvature pairs kept in history
      integer :: memory = 20
      !> Maximum allowed absolute displacement per coordinate (in Bohr)
      real(wp) :: max_step = 0.2_wp
      !> Initial diagonal inverse Hessian
      real(wp), allocatable :: hdiag(:)
      !> History of accepted displacement vectors
      real(wp), allocatable :: s(:, :)
      !> History of gradient difference vectors
      real(wp), allocatable :: y(:, :)
      !> History of inverse curvature products
      real(wp), allocatable :: rho(:)
   contains
      !> Compute the next displacement vector from the current gradient
      procedure :: step
      !> Reset accumulated optimizer history
      procedure :: reset => reset_lbfgs
   end type lbfgs_optimizer

contains


!> Reset accumulated optimizer history
subroutine reset_lbfgs(self)
   !> Instance of the optimizer
   class(lbfgs_optimizer), intent(inout) :: self

   self%iter = 0
   self%has_prev = .false.
   if (allocated(self%s)) self%s(:, :) = 0.0_wp
   if (allocated(self%y)) self%y(:, :) = 0.0_wp
   if (allocated(self%rho)) self%rho(:) = 0.0_wp
end subroutine reset_lbfgs


!> Create new limited memory BFGS optimization driver
subroutine new_lbfgs_optimizer(self, env, input, filter)
   !> Instance of the optimizer
   type(lbfgs_optimizer), intent(out) :: self
   !> Calculation environment
   type(TEnvironment), intent(inout) :: env
   !> Input for the LBFGS optimizer
   type(lbfgs_input), intent(in) :: input
   !> Transformation filter
   class(filter_type), intent(in) :: filter

   self%iter = 0
   self%has_prev = .false.
   self%nvar = filter%get_dimension()
   self%memory = max(0, input%memory)
   self%max_step = input%max_step
   allocate(self%s(self%nvar, self%memory), source=0.0_wp)
   allocate(self%y(self%nvar, self%memory), source=0.0_wp)
   allocate(self%rho(self%memory), source=0.0_wp)
   allocate(self%hdiag(self%nvar), source=1.0_wp)
end subroutine new_lbfgs_optimizer


!> Update displacement using Nocedal's limited-memory BFGS two-loop recursion
subroutine lbfgs_step(iter, has_prev, memory, nvar, max_step, gradient, glast, &
      & displacement, hdiag, s, y, rho)
   !> Number of accepted curvature pairs stored so far
   integer, intent(inout) :: iter
   !> Whether a previous accepted gradient and displacement exist
   logical, intent(inout) :: has_prev
   !> Memory limit for the LBFGS update
   integer, intent(in) :: memory
   !> Number of optimization variables
   integer, intent(in) :: nvar
   !> Maximum allowed absolute displacement per coordinate (in Bohr)
   real(wp), intent(in) :: max_step
   !> Current gradient
   real(wp), intent(in) :: gradient(:)
   !> Gradient at the previous accepted step
   real(wp), intent(in) :: glast(:)
   !> Displacement of the previous accepted step on entry, next step on exit
   real(wp), intent(inout) :: displacement(:)
   !> Initial diagonal inverse Hessian
   real(wp), intent(in) :: hdiag(:)
   !> History of accepted displacement vectors
   real(wp), intent(inout) :: s(:, :)
   !> History of gradient difference vectors
   real(wp), intent(inout) :: y(:, :)
   !> History of inverse curvature products
   real(wp), intent(inout) :: rho(:)

   real(wp), parameter :: curv_tol = 1.0e-8_wp
   real(wp), parameter :: safe_tiny = sqrt(tiny(1.0_wp))
   real(wp), allocatable :: dir(:), qvec(:), yvec(:), alpha(:)
   real(wp) :: sy, ss, yy, snorm, ynorm, gamma, beta, step_max
   integer :: slot, first, mem, idx

   if (nvar <= 0) return

   allocate(qvec(nvar), dir(nvar), yvec(nvar), alpha(memory), source=0.0_wp)

   ! Record curvature pair only after an accepted step with positive curvature
   if (has_prev .and. memory > 0) then
      yvec(:) = gradient - glast
      sy = mctc_dot(displacement, yvec)
      ss = mctc_dot(displacement, displacement)
      yy = mctc_dot(yvec, yvec)
      snorm = sqrt(ss)
      ynorm = sqrt(yy)
      if (snorm > 0.0_wp .and. ynorm > 0.0_wp) then
         if (sy > curv_tol * snorm * ynorm .and. sy > safe_tiny &
               & .and. yy > safe_tiny) then
            iter = iter + 1
            slot = mod(iter - 1, memory) + 1
            s(:, slot) = displacement
            y(:, slot) = yvec
            rho(slot) = 1.0_wp / sy
         end if
      end if
   end if

   if (iter > 0 .and. memory > 0) then
      first = max(1, iter - memory + 1)
      qvec(:) = gradient
      do mem = iter, first, -1
         idx = mod(mem - 1, memory) + 1
         alpha(idx) = rho(idx) * mctc_dot(s(:, idx), qvec)
         qvec(:) = qvec - alpha(idx) * y(:, idx)
      end do

      ! Scale initial inverse Hessian using the most recent accepted pair
      slot = mod(iter - 1, memory) + 1
      yy = mctc_dot(y(:, slot), y(:, slot))
      sy = mctc_dot(s(:, slot), y(:, slot))
      gamma = sy / yy
      if (.not. ieee_is_finite(gamma) .or. gamma <= 0.0_wp) then
         gamma = 1.0_wp
      end if
      dir(:) = gamma * hdiag * qvec

      do mem = first, iter
         idx = mod(mem - 1, memory) + 1
         beta = rho(idx) * mctc_dot(y(:, idx), dir)
         dir(:) = dir + s(:, idx) * (alpha(idx) - beta)
      end do

      ! Fall back to steepest descent if numerical loss of positive definiteness occurs
      if (.not. all(ieee_is_finite(dir)) .or. mctc_dot(gradient, dir) <= 0.0_wp) then
         iter = 0
         dir(:) = hdiag * gradient
      end if
   else
      dir(:) = hdiag * gradient
   end if

   ! Uniformly scale step to keep per-coordinate displacement within max_step
   step_max = maxval(abs(dir))
   if (max_step > 0.0_wp .and. step_max > max_step) then
      displacement(:) = -dir * (max_step / step_max)
   else
      displacement(:) = -dir
   end if

   has_prev = .true.
end subroutine lbfgs_step


!> Compute the next displacement vector from the current gradient
subroutine step(self, val, gcurr, glast, displ, tot_step)
   !> Instance of the optimizer
   class(lbfgs_optimizer), intent(inout) :: self
   !> Current objective value
   real(wp), intent(in) :: val
   !> Current gradient
   real(wp), intent(in) :: gcurr(:)
   !> Gradient at the previous accepted step
   real(wp), intent(in) :: glast(:)
   !> Displacement of the previous accepted step on entry, next step on exit
   real(wp), intent(inout) :: displ(:)
   !> Current optimization cycle
   integer, intent(in) :: tot_step

   call lbfgs_step(self%iter, self%has_prev, self%memory, self%nvar, &
      & self%max_step, gcurr, glast, displ, self%hdiag, self%s, self%y, self%rho)
end subroutine step

end module xtb_pbc_optimizer_lbfgs
