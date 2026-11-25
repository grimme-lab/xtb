! This file is part of xtb.
!
! Copyright (C) 2019-2020 Sebastian Ehlert
! Copyright (C) 2020, NVIDIA CORPORATION. All rights reserved.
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

!> Wrapper for eigensolver routines
module xtb_mctc_lapack_eigensolve
   use xtb_mctc_accuracy, only : sp, dp
   use xtb_mctc_blas, only : mctc_trsm, mctc_trmm, mctc_gemm
   use xtb_mctc_lapack_geneigval, only : lapack_sygvd
   use xtb_mctc_lapack_stdeigval, only : lapack_syevd, lapack_sytrd, &
      & lapack_stedc, lapack_ormtr
   use xtb_mctc_lapack_gst, only : mctc_sygst
   use xtb_mctc_lapack_trf, only : mctc_potrf
   use xtb_mctc_lapack_tri, only : mctc_trtri
   use xtb_type_environment, only : TEnvironment
   use xtb_gpu_ctrl, only : gpuEigActive, gpuSygvd, gpuRampReset
#ifdef USE_CUSOLVER
   use xtb_mctc_global
   use cusolverDn
#endif
   implicit none
   private

   public :: TEigenSolver, init


   !> Column-panel width for upper-triangle congruence A = R^T H R (R = U^-1).
   !> Because standard BLAS has no symmetric R^T H R routine, two full-matrix
   !> blas_trmm calls cost 2*N^3 FLOPs; evaluating only rows 1:jj per column
   !> panel j:jj exploits R^T being lower triangular to compute just the upper
   !> triangle of A in 1*N^3 FLOPs (matching dsygst while using gemm + trmm).
   integer, parameter :: nb = 96


   type :: TEigenSolver
      private
      integer :: n
      integer, allocatable :: iwork(:)
      real(sp), allocatable :: swork(:)
      real(sp), allocatable :: sbmat(:, :)
      real(sp), allocatable :: szmat(:, :)
      real(sp), allocatable :: stau(:)
      real(sp), allocatable :: sesub(:)
      real(sp), allocatable :: swork_trd(:)
      real(dp), allocatable :: dwork(:)
      real(dp), allocatable :: dbmat(:, :)
      real(dp), allocatable :: dzmat(:, :)
      real(dp), allocatable :: dtau(:)
      real(dp), allocatable :: desub(:)
      real(dp), allocatable :: dwork_trd(:)
      !> --gpu: the overlap itself, kept only when the SCC solves go to the
      !> GPU (dbmat holds its inverse Cholesky factor for the CPU path)
      real(dp), allocatable :: dsmat(:, :)
      !> --gpu: the last fact_solve_subspace ran on the GPU and left all
      !> eigenvectors in amat, so fact_backtransform only has to copy them
      logical :: gpu_vecs = .false.
#ifdef USE_CUSOLVER
      integer :: lwork
#endif
   contains
      generic :: solve => sgen_solve, dgen_solve
      procedure :: sgen_solve => solve_ssygvd
      procedure :: dgen_solve => solve_dsygvd
      generic :: fact_solve => sfact_solve, dfact_solve
      procedure :: sfact_solve => solve_ssygvd_factorized
      procedure :: dfact_solve => solve_dsygvd_factorized
      generic :: fact_solve_subspace => sfact_solve_subspace, dfact_solve_subspace
      procedure :: sfact_solve_subspace => solve_ssygvd_fact_subspace
      procedure :: dfact_solve_subspace => solve_dsygvd_fact_subspace
      generic :: fact_backtransform => sfact_backtransform, dfact_backtransform
      procedure :: sfact_backtransform => solve_ssygvd_fact_backtransform
      procedure :: dfact_backtransform => solve_dsygvd_fact_backtransform
   end type TEigenSolver


   interface init
      module procedure :: initSEigenSolver
      module procedure :: initDEigenSolver
   end interface init


contains


subroutine initSEigenSolver(self, env, bmat)
   character(len=*), parameter :: source = 'mctc_lapack_sygvd'
   class(TEigenSolver), intent(out) :: self
   type(TEnvironment), intent(inout) :: env
   real(sp), intent(in) :: bmat(:, :)
   integer :: info, lwork_trd, lda
   real(sp) :: work_trd_q(1), work_orm_q(1)

   self%n = size(bmat, 1)

   allocate(self%swork(1 + 6*self%n + 2*self%n**2))
   allocate(self%iwork(3 + 5*self%n))
   allocate(self%szmat(self%n, self%n), source=0.0_sp)
   allocate(self%stau(self%n), self%sesub(self%n))

   self%sbmat = bmat
   lda = max(1, self%n)
   call lapack_sytrd('U', self%n, self%szmat, lda, self%swork, self%sesub, &
      & self%stau, work_trd_q, -1, info)
   call lapack_ormtr('L', 'U', 'N', self%n, self%n, self%sbmat, lda, self%stau, &
      & self%szmat, lda, work_orm_q, -1, info)
   lwork_trd = max(1, self%n, int(work_trd_q(1)), int(work_orm_q(1)))
   allocate(self%swork_trd(lwork_trd))

   ! Check for Cholesky factorisation
   call mctc_potrf(self%sbmat, info=info)
   if (info /= 0) then
      call env%error("Factorisation of matrix failed", source)
      return
   end if
   call mctc_trtri(self%sbmat, info=info)
   if (info /= 0) then
      call env%error("Inverting matrix failed", source)
   end if

end subroutine initSEigenSolver


subroutine initDEigenSolver(self, env, bmat)
   character(len=*), parameter :: source = 'mctc_lapack_sygvd'
   class(TEigenSolver), intent(out) :: self
   type(TEnvironment), intent(inout) :: env
   real(dp), intent(in) :: bmat(:, :)
#ifdef USE_CUSOLVER
   integer :: istat, lwork
   ! dummy is only a dummy argument used to query the workspace size needed
   ! for cuSolverDnDsygvd -- it is okay to pass an empty array to cuSolverDnDsygvd_bufferSize
   real(dp) :: dummy(:) 
#endif
   integer :: info, ldwork_cpu, lwork_trd, lda
   real(dp) :: work_trd_q(1), work_orm_q(1)

   self%n = size(bmat, 1)
   ldwork_cpu = 1 + 6*self%n + 2*self%n**2

#ifdef USE_CUSOLVER
   istat = cusolverDnDsygvd_bufferSize(cusolverDnH, CUSOLVER_EIG_TYPE_1, &
     CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER, self%n, dummy,    &
     self%n, dummy, self%n, dummy, lwork)
   if (istat /= 0) then
      call env%error("failed to get dygvd buffer size", source)
   end if

   self%lwork = lwork
   allocate(self%dwork(max(lwork, ldwork_cpu)))
#else
   allocate(self%dwork(ldwork_cpu))
#endif
   allocate(self%iwork(3 + 5*self%n))
   allocate(self%dzmat(self%n, self%n), source=0.0_dp)
   allocate(self%dtau(self%n), self%desub(self%n))

   self%dbmat = bmat
   if (gpuEigActive(self%n)) self%dsmat = bmat
   lda = max(1, self%n)
   call lapack_sytrd('U', self%n, self%dzmat, lda, self%dwork, self%desub, &
      & self%dtau, work_trd_q, -1, info)
   call lapack_ormtr('L', 'U', 'N', self%n, self%n, self%dbmat, lda, self%dtau, &
      & self%dzmat, lda, work_orm_q, -1, info)
   lwork_trd = max(1, self%n, int(work_trd_q(1)), int(work_orm_q(1)))
   allocate(self%dwork_trd(lwork_trd))

   ! Check for Cholesky factorisation
   call mctc_potrf(self%dbmat, info=info)
   if (info /= 0) then
      call env%error("Factorisation of matrix failed", source)
      return
   end if
   call mctc_trtri(self%dbmat, info=info)
   if (info /= 0) then
      call env%error("Inverting matrix failed", source)
   end if

   !> A new solver means a new SCF, so the GPU precision ramp starts over.
   !> Without this a geometry optimisation would stay in FP64 from the second
   !> cycle on and lose most of the speedup.
   call gpuRampReset()

end subroutine initDEigenSolver


subroutine solve_ssygvd(self, env, amat, bmat, eval)
   character(len=*), parameter :: source = 'mctc_lapack_sygvd'
   class(TEigenSolver), intent(inout) :: self
   type(TEnvironment), intent(inout) :: env
   real(sp), intent(inout) :: amat(:, :)
   real(sp), intent(in) :: bmat(:, :)
   real(sp), intent(out) :: eval(:)
   integer :: info, lswork, liwork

   self%sbmat(:, :) = bmat

   lswork = size(self%swork)
   liwork = size(self%iwork)
   call lapack_sygvd(1, 'v', 'u', self%n, amat, self%n, self%sbmat, self%n, eval, &
      & self%swork, lswork, self%iwork, liwork, info)

   if (info /= 0) then
      call env%error("Failed to solve eigenvalue problem", source)
   end if

end subroutine solve_ssygvd


subroutine solve_dsygvd(self, env, amat, bmat, eval)
   character(len=*), parameter :: source = 'mctc_lapack_sygvd'
   class(TEigenSolver), intent(inout) :: self
   type(TEnvironment), intent(inout) :: env
   real(dp), intent(inout) :: amat(:, :)
   real(dp), intent(in) :: bmat(:, :)
   real(dp), intent(out) :: eval(:)
   integer :: info, ldwork, liwork
#ifdef USE_CUSOLVER
   integer :: istat
#endif

   self%dbmat(:, :) = bmat

   !> cuSOLVER with the FP32 -> FP64 precision ramp (--gpu).  A negative
   !> return leaves everything untouched and we fall through to LAPACK.
   if (gpuEigActive(self%n)) then
      info = gpuSygvd(self%n, amat, self%dbmat, eval)
      if (info == 0) return
      if (info > 0) then
         call env%error("GPU eigensolver failed after overwriting the Hamiltonian", source)
         return
      end if
   end if

#ifdef USE_CUSOLVER
   !$acc enter data copyin(amat, self%dbmat, eval, info) create(self%dwork)

   !$acc host_data use_device(amat, self%dbmat, eval, self%dwork, info)
   istat = cusolverDnDsygvd(cusolverDnH, CUSOLVER_EIG_TYPE_1, &
     CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_UPPER, self%n, amat, self%n, &
     self%dbmat, self%n, eval, self%dwork, self%lwork, info)
   !$acc end host_data

   !$acc exit data copyout(amat, self%dbmat, eval, info) delete(self%dwork)

   if (istat /= 0) then
      call env%error("cuSovlerDnDsygvd failed", source)
   end if
#else
   ldwork = size(self%dwork)
   liwork = size(self%iwork)
   call lapack_sygvd(1, 'v', 'u', self%n, amat, self%n, self%dbmat, self%n, eval, &
      & self%dwork, ldwork, self%iwork, liwork, info)
#endif

   if (info /= 0) then
      call env%error("Failed to solve eigenvalue problem", source)
   end if

end subroutine solve_dsygvd


subroutine solve_ssygvd_factorized(self, env, amat, bmat_factorized, eval)
   character(len=*), parameter :: source = 'mctc_lapack_ssygvd_factorized'
   class(TEigenSolver), intent(inout) :: self
   type(TEnvironment), intent(inout) :: env
   real(sp), intent(inout) :: amat(:, :)
   real(sp), intent(in) :: bmat_factorized(:, :)
   real(sp), intent(out) :: eval(:)
   integer :: info, lswork, liwork

   lswork = size(self%swork)
   liwork = size(self%iwork)

   call mctc_sygst(amat, bmat_factorized, itype=1, uplo='u', info=info)

   if (info /= 0) then
      call env%error("Failed to reduce eigenvalue problem", source)
      return
   end if

   call lapack_syevd('v', 'u', self%n, amat, self%n, eval, self%swork, lswork, &
      & self%iwork, liwork, info)

   if (info /= 0) then
      call env%error("Failed to compute eigenvalues and eigenvectors", source)
      return
   end if

   call mctc_trsm(bmat_factorized, amat, side='l', uplo='u', transa='n', &
      & diag='n', alpha=1.0_sp, m=self%n, n=self%n)

end subroutine solve_ssygvd_factorized


subroutine solve_dsygvd_factorized(self, env, amat, bmat_factorized, eval)
   character(len=*), parameter :: source = 'mctc_lapack_dsygvd_factorized'
   class(TEigenSolver), intent(inout) :: self
   type(TEnvironment), intent(inout) :: env
   real(dp), intent(inout) :: amat(:, :)
   real(dp), intent(in) :: bmat_factorized(:, :)
   real(dp), intent(out) :: eval(:)
   integer :: info, ldwork, liwork

   ldwork = size(self%dwork)
   liwork = size(self%iwork)

   call mctc_sygst(amat, bmat_factorized, itype=1, uplo='u', info=info)

   if (info /= 0) then
      call env%error("Failed to reduce eigenvalue problem", source)
      return
   end if

   call lapack_syevd('v', 'u', self%n, amat, self%n, eval, self%dwork, ldwork, &
      & self%iwork, liwork, info)

   if (info /= 0) then
      call env%error("Failed to compute eigenvalues and eigenvectors", source)
      return
   end if

   call mctc_trsm(bmat_factorized, amat, side='l', uplo='u', transa='n', &
      & diag='n', alpha=1.0_dp, m=self%n, n=self%n)

end subroutine solve_dsygvd_factorized


subroutine solve_ssygvd_fact_subspace(self, env, amat, eval, cmat, m_sub)
   character(len=*), parameter :: source = 'mctc_lapack_ssygvd_fact_subspace'
   class(TEigenSolver), intent(inout) :: self
   type(TEnvironment), intent(inout) :: env
   real(sp), intent(inout) :: amat(:, :)
   real(sp), intent(out) :: eval(:)
   real(sp), intent(inout), optional :: cmat(:, :)
   integer, intent(in), optional :: m_sub
   integer :: j, jj, k, info, lswork, liwork, lswork_trd

   lswork_trd = size(self%swork_trd)
   lswork = size(self%swork)
   liwork = size(self%iwork)

   do j = 1, self%n
      do jj = 1, j - 1
         amat(j, jj) = amat(jj, j)
      end do
   end do
   do j = 1, self%n, nb
      jj = min(self%n, j + nb - 1)
      k = jj - j + 1
      self%szmat(1:jj, j:jj) = amat(1:jj, j:jj)
      call mctc_trmm(self%sbmat(j:jj, j:jj), self%szmat(:, j:jj), side='R', &
         & uplo='U', transa='N', diag='N', alpha=1.0_sp, m=jj, n=k)
      if (j > 1) then
         call mctc_gemm(amat, self%sbmat(:, j:jj), self%szmat(:, j:jj), &
            & alpha=1.0_sp, beta=1.0_sp, m=jj, n=k, k=j - 1)
      end if
      call mctc_trmm(self%sbmat, self%szmat(:, j:jj), side='L', uplo='U', &
         & transa='T', diag='N', alpha=1.0_sp, m=jj, n=k)
   end do
   do j = 1, self%n
      amat(1:j, j) = self%szmat(1:j, j)
   end do

   call lapack_sytrd('U', self%n, amat, self%n, eval, self%sesub, self%stau, &
      & self%swork_trd, lswork_trd, info)
   if (info == 0) then
      call lapack_stedc('I', self%n, eval, self%sesub, self%szmat, self%n, &
         & self%swork, lswork, self%iwork, liwork, info)
   end if
   if (info /= 0) then
      call env%error("Failed to compute eigenvalues and eigenvectors", source)
      return
   end if

   if (present(m_sub) .and. present(cmat)) then
      if (m_sub > 0) then
         call self%fact_backtransform(env, amat, cmat, 1, m_sub)
      end if
   end if

end subroutine solve_ssygvd_fact_subspace


subroutine solve_dsygvd_fact_subspace(self, env, amat, eval, cmat, m_sub)
   character(len=*), parameter :: source = 'mctc_lapack_dsygvd_fact_subspace'
   class(TEigenSolver), intent(inout) :: self
   type(TEnvironment), intent(inout) :: env
   real(dp), intent(inout) :: amat(:, :)
   real(dp), intent(out) :: eval(:)
   real(dp), intent(inout), optional :: cmat(:, :)
   integer, intent(in), optional :: m_sub
   integer :: j, jj, k, info, ldwork, liwork, ldwork_trd

   self%gpu_vecs = .false.
   if (allocated(self%dsmat)) then
      ! --gpu: the full generalised problem on the device, with the FP32 -> FP64
      ! precision ramp.  amat comes back holding every eigenvector, so there is
      ! no back-transform left to defer.
      info = gpuSygvd(self%n, amat, self%dsmat, eval)
      if (info > 0) then
         call env%error("GPU eigensolver failed after overwriting the Hamiltonian", source)
         return
      end if
      if (info == 0) then
         self%gpu_vecs = .true.
         if (present(m_sub) .and. present(cmat)) then
            if (m_sub > 0) call self%fact_backtransform(env, amat, cmat, 1, m_sub)
         end if
         return
      end if
   end if

   ldwork_trd = size(self%dwork_trd)
   ldwork = size(self%dwork)
   liwork = size(self%iwork)

   do j = 1, self%n
      do jj = 1, j - 1
         amat(j, jj) = amat(jj, j)
      end do
   end do
   do j = 1, self%n, nb
      jj = min(self%n, j + nb - 1)
      k = jj - j + 1
      self%dzmat(1:jj, j:jj) = amat(1:jj, j:jj)
      call mctc_trmm(self%dbmat(j:jj, j:jj), self%dzmat(:, j:jj), side='R', &
         & uplo='U', transa='N', diag='N', alpha=1.0_dp, m=jj, n=k)
      if (j > 1) then
         call mctc_gemm(amat, self%dbmat(:, j:jj), self%dzmat(:, j:jj), &
            & alpha=1.0_dp, beta=1.0_dp, m=jj, n=k, k=j - 1)
      end if
      call mctc_trmm(self%dbmat, self%dzmat(:, j:jj), side='L', uplo='U', &
         & transa='T', diag='N', alpha=1.0_dp, m=jj, n=k)
   end do
   do j = 1, self%n
      amat(1:j, j) = self%dzmat(1:j, j)
   end do

   call lapack_sytrd('U', self%n, amat, self%n, eval, self%desub, self%dtau, &
      & self%dwork_trd, ldwork_trd, info)
   if (info == 0) then
      call lapack_stedc('I', self%n, eval, self%desub, self%dzmat, self%n, &
         & self%dwork, ldwork, self%iwork, liwork, info)
   end if
   if (info /= 0) then
      call env%error("Failed to compute eigenvalues and eigenvectors", source)
      return
   end if

   if (present(m_sub) .and. present(cmat)) then
      if (m_sub > 0) then
         call self%fact_backtransform(env, amat, cmat, 1, m_sub)
      end if
   end if

end subroutine solve_dsygvd_fact_subspace


subroutine solve_ssygvd_fact_backtransform(self, env, amat, cmat, ilo, ihi)
   character(len=*), parameter :: source = 'mctc_lapack_ssygvd_fact_backtransform'
   class(TEigenSolver), intent(inout) :: self
   type(TEnvironment), intent(inout) :: env
   real(sp), intent(in) :: amat(:, :)
   real(sp), intent(inout) :: cmat(:, :)
   integer, intent(in) :: ilo, ihi
   integer :: m, info, lswork_trd

   m = ihi - ilo + 1
   if (m <= 0) return
   lswork_trd = size(self%swork_trd)

   call lapack_ormtr('L', 'U', 'N', self%n, m, amat, self%n, self%stau, &
      & self%szmat(:, ilo:ihi), self%n, self%swork_trd, lswork_trd, info)
   if (info /= 0) then
      call env%error("Failed to back-transform eigenvectors", source)
      return
   end if
   call mctc_trmm(self%sbmat, self%szmat(:, ilo:ihi), side='L', uplo='U', &
      & transa='N', diag='N', alpha=1.0_sp, m=self%n, n=m)
   cmat(:, ilo:ihi) = self%szmat(:, ilo:ihi)

end subroutine solve_ssygvd_fact_backtransform


subroutine solve_dsygvd_fact_backtransform(self, env, amat, cmat, ilo, ihi)
   character(len=*), parameter :: source = 'mctc_lapack_dsygvd_fact_backtransform'
   class(TEigenSolver), intent(inout) :: self
   type(TEnvironment), intent(inout) :: env
   real(dp), intent(in) :: amat(:, :)
   real(dp), intent(inout) :: cmat(:, :)
   integer, intent(in) :: ilo, ihi
   integer :: m, info, ldwork_trd

   m = ihi - ilo + 1
   if (m <= 0) return
   if (self%gpu_vecs) then
      cmat(:, ilo:ihi) = amat(:, ilo:ihi)
      return
   end if
   ldwork_trd = size(self%dwork_trd)

   call lapack_ormtr('L', 'U', 'N', self%n, m, amat, self%n, self%dtau, &
      & self%dzmat(:, ilo:ihi), self%n, self%dwork_trd, ldwork_trd, info)
   if (info /= 0) then
      call env%error("Failed to back-transform eigenvectors", source)
      return
   end if
   call mctc_trmm(self%dbmat, self%dzmat(:, ilo:ihi), side='L', uplo='U', &
      & transa='N', diag='N', alpha=1.0_dp, m=self%n, n=m)
   cmat(:, ilo:ihi) = self%dzmat(:, ilo:ihi)

end subroutine solve_dsygvd_fact_backtransform

end module xtb_mctc_lapack_eigensolve
