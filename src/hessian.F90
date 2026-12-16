! This file is part of xtb.
!
! Copyright (C) 2017-2021 Stefan Grimme
! Copyright (C) 2026 Leopold M. Seidler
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

module xtb_hessian
   use xtb_mctc_accuracy, only : wp
   use xtb_freq_io, only : rdhess, wrhess, writeHessianOut, &
      & write_tm_vibspectrum, g98fake, g98fake2, rddipd
   use xtb_freq_project, only : projectHessian, trproj
   use xtb_compliance, only : compliance_driver
   implicit none
   private

   public :: numhess
   public :: trproj, rdhess, g98fake2, distort, write_tm_vibspectrum
   public :: rescale_freq
contains

subroutine numhess( &
      & env,mol,chk0,calc, &
      & egap,et,maxiter,etot,gr,sr,res)
   use xtb_mctc_accuracy, only : wp
!$ use omp_lib

   use xtb_mctc_convert
   use xtb_mctc_blas
   use xtb_mctc_lapack, only : mctc_syev

!! ========================================================================
!  type definitions
   use xtb_type_environment
   use xtb_type_molecule
   use xtb_type_restart
   use xtb_type_calculator
   use xtb_type_data

   use xtb_setparam
   use xtb_splitparam
   use xtb_fixparam
   use xtb_metadynamic

   use xtb_ptb_calculator, only: TPTBCalculator, newPTBcalculator

   implicit none

   !> Source of errors in the main program unit
   character(len=*), parameter :: source = "hessian_numhess"

   !> Calculation environment
   type(TEnvironment), intent(inout) :: env
   type(TMolecule), intent(inout) :: mol
   integer, intent(in)    :: maxiter
   type(TRestart),intent(inout) :: chk0
   class(TCalculator), intent(inout) :: calc
   !> Calculators for inserted PTB intensities
   class(TCalculator), allocatable :: calc_intensity
   type(TPTBCalculator), allocatable :: ptb
   !<<<<<<<<<<<<<<<<<<
   real(wp) :: eel
   real(wp) :: ebias
   real(wp) :: alp1,alp2
   real(wp),intent(inout) :: etot
   real(wp),intent(in)    :: et
   real(wp),intent(inout) :: egap
   real(wp),intent(inout) :: gr(3,mol%n)
   real(wp),intent(inout) :: sr(3,3)
   type(freq_results),intent(out) :: res

   type(TRestart) :: chk
   type(scc_results) :: sccr,sccl
   real(wp) :: rij(3),step,zpve,t1,t0,dumi,dum,xsum
   real(wp) :: dumj,acc,w0,w1,step2,aa,bb,cc,scalh,hof,h298
   real(wp) :: sum1,sum2,trdip(3),dipole(3)
   real(wp) :: trpol(3),sl(3,3)
   integer  :: n3,i,j,k,ic,jc,ia,ja,ii,jj,info,a,b,ri,rj
   integer  :: nread,kend,lowmode,nzero,nproj
   integer  :: nonfrozh
   integer, allocatable :: nb(:,:)
   integer, allocatable :: indx(:),molvec(:),izero(:)
   real(wp),allocatable :: bond(:,:)

!$ integer  :: nproc

   real(wp),allocatable :: h (:,:), h_dummy(:,:)
   real(wp),allocatable :: htb (:,:)
   real(wp),allocatable :: hbias (:,:)
   real(wp),allocatable :: hss(:)
   real(wp),allocatable :: hsb(:)
   real(wp),allocatable :: fc_tb(:)
   real(wp),allocatable :: fc_bias(:)
   real(wp),allocatable :: v(:)
   real(wp),allocatable :: freq_scal(:)
   real(wp),allocatable :: isqm(:)
   real(wp),allocatable :: gl  (:,:)
   real(wp),allocatable :: pold(:)
   real(wp),allocatable :: dipd(:,:), dalphadr(:,:), dalphadq(:,:)
   real(wp),allocatable :: amass_au(:), amass_amu(:)
   real(wp) :: asq, gamsq

   ! final residual error in approximating gradients using odlr hessian
   real(wp) :: final_err

   type(TMolecule) :: tmol

   logical :: ex,rd
   integer :: ich ! file handle
   integer :: err
   character(len=:),allocatable :: hname,fname
   logical :: exitRun
   character(len=128) :: errStr

   n3=3*mol%n
   call res%allocate(mol%n)
   res%n3true = n3-3*freezeset%n

   allocate(hss(n3*(n3+1)/2),hsb(n3*(n3+1)/2),h(n3,n3),htb(n3,n3),hbias(n3,n3), &
      & gl(3,mol%n),isqm(n3),dipd(3,n3), amass_amu(n3), &
      & pold(n3),nb(20,mol%n),indx(mol%n),molvec(mol%n),bond(mol%n,mol%n), &
      & freq_scal(n3),fc_tb(n3),fc_bias(n3),amass_au(n3), h_dummy(n3,n3), izero(n3))

   if (set%elprop == p_elprop_alpha) then
      allocate(dalphadr(6,n3), source = 0.0_wp)
      allocate(dalphadq(6,n3), source = 0.0_wp)
   end if

   rd=.false.
   ! step length
   step=set%step_hess
   if(set%extcode.eq.5) step=step*2.0_wp ! MOPAC is not very accurate
   ! SCC accuraccy
   if (allocated(set%accu_hess)) then
      acc = set%accu_hess
   else if ((set%runtyp == p_run_ohess .or. set%runtyp == p_run_bhess) &
         & .and. .not. set%acc_set) then
      acc = min(0.2_wp, set%acc)
   else
      acc = set%acc
   end if
   scalh=set%scale_hess

   call calc%singlepoint(env, mol, chk0, 0, .true., res%etot, res%grad, sr, egap, sccr)

   if (set%runtyp.eq.p_run_bhess) then
   write(env%unit,'(''kpush                :'',F10.5)') metaset%factor(metaset%nstruc)
   write(env%unit,'(''alpha                :'',F10.5)') metaset%global_width
   end if
   write(env%unit,'(''step length          :'',F10.5)') step
   write(env%unit,'(''SCC accuracy         :'',F10.5)') acc
   write(env%unit,'(''Hessian scale factor :'',F10.5)') scalh
   write(env%unit,'(''frozen atoms in %    :'',F10.5,i5)') &
      & real(freezeset%n,wp)/real(mol%n,wp)*100,freezeset%n

   res%gnorm = norm2(res%grad)
   write(env%unit,'(''RMS gradient         :'',F10.5)', advance='no') res%gnorm
   if(res%gnorm.gt.0.002_wp) then
      write(env%unit, '(1x,"!! INCOMPLETELY OPTIMIZED GEOMETRY !!")')
      call env%warning('Hessian on incompletely optimized geometry!', source)
      call env%check(exitRun)
      if (exitRun) return
   else
      write(env%unit, '(a)')
   end if

   res%linear = mol%linear
   step2=0.5_wp/step
   calc%accuracy=acc ! set SCC accuracy for numerical Hessian !

   h = 0.0_wp
   htb = 0.0_wp
   hbias = 0.0_wp

!! ========================================================================
!  Hessian part -----------------------------------------------------------

   if (set%o1numhess) then
      h = 0.0_wp
      dipd = 0.0_wp
      pold = 0.0_wp
      indx = [(i, i = 1, mol%n)]
      if (set%elprop == p_elprop_alpha) then
         call calc%hessian(env, mol, chk0, indx, step, h, dipd, dalphadr, &
            & odlr=.true., final_err=final_err)
      else
         call calc%hessian(env, mol, chk0, indx, step, h, dipd, odlr=.true., final_err=final_err)
      end if
      call env%check(exitRun)
      if (exitRun) then
         calc%accuracy=set%acc ! reset SCC accuracy !
         return
      end if
      write(env%unit, '(A,1X,ES12.4)') "Error norm for predicted gradient (ODLR Hessian):", final_err
   else if(freezeset%n.gt.0) then
      ! for frozfc of about 10 the frozen modes
      ! approach 5000 cm-1, i.e., come too close to
      ! the real ones
      nonfrozh=mol%n-freezeset%n
      do a = 1,mol%n
         res%freq(3*(a-1)+1:3*(a-1)+3)=float(a)
      enddo
      do a=1,freezeset%n
         k = freezeset%atoms(a)
         res%freq(3*(k-1)+1:3*(k-1)+3)=k*100000.0_wp
      enddo
      call sortind(3*mol%n,res%freq)
      do a=1,nonfrozh
         indx(a)=int(res%freq(3*a))
      enddo
      do a=nonfrozh+1,mol%n
         indx(a)=int(res%freq(3*a)/100000.0_wp)
      enddo
      res%freq(:) = 0.0_wp
      write(*,'(''atoms frozen in Hessian calc.:'',10i4)') &
         & indx(nonfrozh+1:mol%n)

      h = 0.0_wp
      dipd = 0.0_wp
      pold = 0.0_wp
      call calc%hessian(env, mol, chk0, indx(:nonfrozh), step, h, dipd)
   else
!! ------------------------------------------------------------------------
!  normal case
!! ------------------------------------------------------------------------
      h = 0.0_wp
      dipd = 0.0_wp
      pold = 0.0_wp
      indx = [(i, i = 1, mol%n)]
      call calc%hessian(env, mol, chk0, indx, step, h, dipd)

      !> PTB entry for dipgrad calculation
      if (set%ptbsetup%ptb_in_hessian) then
         write(env%unit, '(a,a,a)') "Hessian matrix computed using ", trim(adjustl(set%ptbsetup%hessmethod)), "."
         allocate (ptb)
         call newPTBCalculator(env, mol, ptb)
         call env%check(exitRun)
         if (exitRun) then
            calc%accuracy=set%acc ! reset SCC accuracy !
            call env%error("Could not construct new calculator", source)
            return
         end if
         call move_alloc(ptb, calc_intensity)

         call calc_intensity%writeInfo(env%unit, mol)
         write(env%unit, '(a)') "Calculating vibrational intensities using PTB ..."
         if (set%elprop == p_elprop_alpha) then
            call calc_intensity%hessian(env, mol, chk0, indx, step, h_dummy, dipd, dalphadr)
         else
            call calc_intensity%hessian(env, mol, chk0, indx, step, h_dummy, dipd)
         end if
         write(env%unit, '(a)') "... done."

         deallocate (calc_intensity, h_dummy)
      end if
   endif
   
   calc%accuracy=set%acc ! reset SCC accuracy !

!  Hessian done -----------------------------------------------------------
!! ========================================================================

   if (set%runtyp.eq.p_run_bhess) call numhess_rmsd(env,mol,hbias)

   if(set%mode_extrun .eq. p_ext_turbomole .AND. set%runtyp.eq.p_run_bhess) then 
        h = h + hbias !h is biased
   end if

   if(freezeset%n.gt.0)then
      ! inverse mass array
      do a = 1, mol%n
         ia = indx(a)
         do ic = 1, 3
            ii = (ia-1)*3+ic
            amass_amu(ii)=1.0_wp/sqrt(atmass(ia))
            amass_au(ii)=amass_amu(ii)/sqrt(amutoau)
         enddo
      enddo
      do a = 1, nonfrozh
         ia = indx(a)
         do ic = 1, 3
            ii = (ia-1)*3+ic
            do b = 1, nonfrozh
               ja = indx(b)
               do jc = 1, 3
                  jj = (ja-1)*3+jc
                  if(abs(h(ii,jj)-h(jj,ii)).gt.1.d-2) then
                     write(errStr,'(a,1x,i0,1x,i0,1x,a,1x,es14.6,1x,es14.6)') &
                        & 'Hessian element ',i,j,' is not symmetric:',h(i,j),h(j,i)
                     call env%warning(trim(errStr), source)
                  endif
                  h(jj,ii) = 0.5_wp*(h(ii,jj)+h(jj,ii))
               enddo
            enddo
         enddo
      enddo
      ! at this point the H matrix has zeros in the frozen atom block
      do a = nonfrozh+1,mol%n
         ia = indx(a)
         do ic = 1, 3
            ii = (ia-1)*3+ic
            h(:, ii) = 0.0_wp
            h(ii, :) = 0.0_wp
            h(ii,ii)=freezeset%fc   ! fill frozen diagonal block only
         enddo
      enddo
      res%hess = h ! copy
   else
      ! symmetrize
      do i=1,n3
         do j=1,n3
            res%hess(j,i)=(h(i,j)+h(j,i))*0.5_wp
            if(abs(h(i,j)-h(j,i)).gt.1.d-2) then
               write(errStr,'(a,1x,i0,1x,i0,1x,a,1x,es14.6,1x,es14.6)') &
                  & 'Hessian element ',i,j,' is not symmetric:',h(i,j),h(j,i)
               call env%warning(trim(errStr), source)
            endif
         enddo
      enddo
      ! inverse mass array
      do ia = 1, mol%n
         do ic = 1, 3
            ii = (ia-1)*3+ic
            amass_amu(ii)=1.0_wp/sqrt(atmass(ia))
            amass_au(ii)=amass_amu(ii)/sqrt(amutoau)
        enddo
      enddo
   endif

   if (mol%n > 1 .and. freezeset%n == 0 .and. .not. set%periodic) then
      call compliance_driver(env, mol, res%hess)
      call env%check(exitRun)
      if (exitRun) return
   end if

   if (set%pr_dftbp_hessian_out) then
      call writeHessianOut('hessian.out', res%hess)
      write(env%unit, '(A)') "DFTB+ style hessian.out written"
   end if

   ! prepare all for diag
   ! copy
   k=0
   do i=1,n3
      do j=1,i
         k=k+1
         hss(k)=res%hess(j,i)
      enddo
   enddo
   ! same for bhess run
   if (set%runtyp.eq.p_run_bhess) then
      k=0
      do i=1,n3
         do j=1,i
            k=k+1
            hsb(k)=hbias(j,i)
         enddo
      enddo
   end if
   ! include masses
   k=0
   do i=1,n3
      do j=1,i
         k=k+1
         res%hess(j,i)=hss(k)*amass_au(i)*amass_au(j)
         res%hess(i,j)=res%hess(j,i)
      enddo
   enddo
   ! same for bhess run
   if (set%runtyp.eq.p_run_bhess) then
      k=0
      do i=1,n3
         do j=1,i
            k=k+1
            hbias(j,i)=hsb(k)*amass_au(i)*amass_au(j)
            hbias(i,j)=hbias(j,i)
         enddo
      enddo
   end if
   ! Translational and rotational projection is defined in mass-weighted
   ! Cartesian coordinates. This is equivalent to transforming the
   ! mass-weighted Hessian to its 3N-6 (3N-5 for linear molecules)
   ! vibrational subspace before diagonalization.
   if (fixset%n > 0) then
      ! Fixed coordinates remove overall translation. Project the fixed
      ! Cartesian directions together with the rotations about axes through
      ! all fixed atoms.
      call projectHessian(res%hess, mol, .false., .true., &
         & fixedAtoms=fixset%atoms(:fixset%n), nModes=nproj)
      if (set%runtyp == p_run_bhess) then
         call projectHessian(hbias, mol, .false., .true., &
            & fixedAtoms=fixset%atoms(:fixset%n))
      end if
   else
      call projectHessian(res%hess, mol, .true., .true., nModes=nproj)
      if (set%runtyp == p_run_bhess) then
         call projectHessian(hbias, mol, .true., .true.)
      end if
   end if

   ! Convert the correctly projected Hessians back to Cartesian coordinates
   ! for the non-mass-weighted Turbomole output files.
   k=0
   do i=1,n3
      do j=1,i
         k=k+1
         hss(k)=res%hess(j,i)/(amass_au(i)*amass_au(j))
         if (set%runtyp == p_run_bhess) then
            hsb(k)=hbias(j,i)/(amass_au(i)*amass_au(j))
         end if
      enddo
   enddo

   ! non mass weighted Hessian in hss
   hname = 'hessian'
   write(env%unit,'(a)')
   write(env%unit,'("writing file <",a,">, containing the non-mass-weighted, projected Hessian matrix in atomic units (Eₕ/Bohr²).")') hname
   call wrhess(n3,hss,hname)

   ! non mass weighted biased Hessian in hsb
   if (set%runtyp .eq. p_run_bhess) then
      hname = 'hessian_sph'
      write (env%unit, '(a)')
      write (env%unit, '("writing file <",a,">.")') hname
      call wrhess(n3, hsb, hname)
   end if

   ! Apply the user-selected frequency scale only to the Hessians used for
   ! vibrational analysis, not to the Cartesian Hessian output files.
   res%hess = res%hess*scalh
   if (set%runtyp == p_run_bhess) hbias = hbias*scalh

   ! calcualte htb without RMSD bias
   if (set%runtyp.eq.p_run_bhess) htb=res%hess-hbias
   ! diag
   call mctc_syev(res%hess, res%freq, jobz='V', uplo='U', info=info)
   if(info.ne.0) then
      call env%error('Diagonalization of hessian failed', source)
      return
   end if

   if (set%runtyp.eq.p_run_bhess) then
      ! the Hessians are mass-weighted in atomic units here
      call rescale_freq(n3,amutoau,htb,res%hess,hbias,res%freq,fc_tb,fc_bias,freq_scal)
   else
      freq_scal(1:n3) = 1.0_wp
   end if 

   write(env%unit,'(a)')
   write(env%unit,'(1x,a)') 'projected vibrational frequencies (cm⁻¹)'
   k=0
   izero=[(i, i=1,n3)]
   do i=1,n3
      ! Eigenvalues in atomic units, convert to wavenumbers
      res%freq(i)=autorcm*sign(sqrt(abs(res%freq(i))),res%freq(i))
      if(abs(res%freq(i)).lt.0.01_wp) then
         k=k+1
         izero(k)=i
      endif
   enddo
   nzero=k

   ! scale frequencies
   if (set%runtyp.eq.p_run_bhess) then
      do j=1,n3
         res%freq(j)=freq_scal(j)*res%freq(j)
      end do
   end if

   if (set%verbose.and.set%runtyp.eq.p_run_bhess) then
      write(env%unit,'(4x,"freq   fc_tb      fc_bias    scal")')
      do i=1,n3
         write(env%unit,'(f8.2,2x,f9.6,2x,f9.6,2x,f7.4)') &
         res%freq(i),fc_tb(i),fc_bias(i),freq_scal(i)
      end do
      write(env%unit,*)
   end if

   ! sort such that rot/trans are modes 1:6, H/isqm are scratch
   h = 0.0_wp
   isqm = 0.0_wp
   if (mol%n > 1) then
      kend=0
      if (freezeset%n == 0) then
         ! number of rot/trans (and fixed) modes removed by the projection
         kend=nproj
         if (nzero < kend) then
            call env%error('Too few rot/trans modes found, hessian is unusable', &
               & source)
            return
         endif
         do k=1,kend
            h(1:n3,k)=res%hess(1:n3,izero(k))
            isqm(  k)=res%freq(izero(k))
         enddo
      else if (freezeset%n <= 2) then
         ! for systems with one fixed atom, there should be 2 and 3 degrees of freedom for linear and non-linear systems, respectively
         ! for systems with two fixed atoms, there should be 0 and 1 degrees of freedom for linear and non-linear systems, respectively
         ! for linear systems with more than two fixed atoms, there should be 0 degrees of freedom
         ! for non-linear systems unless one fixes three atoms defines plane, 1 degree of freedom will exist, otherwise there should be 0 degrees of freedom
         ! anyway, the check here will become more complex and therefore it is not impemented
         ! NOTE: it is not necessary lowest N frequencies
         call env%error("check for <=2 frozen atoms not implemented", source)
         return
         ! for three atom systems we assume that the plane was constructed (or linear system is used)
      endif
      j=kend
      do k=1,n3
         if(abs(res%freq(k)).gt.0.01_wp)then
            j=j+1
            if(j.gt.n3) then
               call env%error('internal error while sorting hessian', source)
               return
            end if
            h(1:n3,j)=res%hess(1:n3,k)
            isqm(  j)=res%freq(   k)
         endif
      enddo
   end if
   res%hess = h
   res%freq = isqm
   call PREIGF(env%unit,res%freq,res%n3true)

   ! reduced mass
   res%lowmode=1
   k=0
   do i=1,n3
      if(res%freq(i).lt.set%mode_vthr) res%lowmode=i
      xsum = 0.0_wp
      k = k + 1
      do ia=1,mol%n
         do ic=1,3
            ii = (ia-1)*3+ic
            ! Take amass_amu -> we want the reduced mass in g/mol (amu) and not in atomic units
            xsum = xsum + (amass_amu(ii))**2 * (res%hess(ii,i))**2
         enddo
      enddo
      if (xsum > 0.0_wp) then
         res%rmass(i) = 1.0_wp / xsum
      else
         res%rmass(i) = 0.0_wp
      end if
   enddo

   !--- IR intensity ---! (holds in a similar fashion also for Raman)
      !  1. res%hess corresponds to the orthonormal eigenvectors of the mass-weighted Hessian
      !     matrix (-> normal modes of vibration). By mass-weighting the Hessian matrix,
      !     the normal modes are transformed into the mass-weighted space ("Q basis"), and
      !     have the units [sqrt(mass) * length]
      !     To obtain purely cartesian coordinates (-> transforming back into the Cartesian space),
      !     the mass-weighted normal modes have to be divided by the square root of the mass of the respective atom.
      !
      !  2. res%hess(j,i) is the matrix which transforms a derivative with
      !     respect to the j-th cartesian coordinate ("dipd") into a derivative with
      !     respect to the i-th normal coordinate.
      !
      !  3. amass_au(j) = 1/sqrt(m(j)); m(j) is given in atomic units (a.u.).
      !
      !  4. matmul(D x H) = U
      !
      !  5. D = dipd(3,n3); H = res%hess(n3:n3); U = Matrix with dipol derivatives
      !                                              in x, y and z direction per mode
      !
      ! Generally nice reads for understanding the necessity of mass-weighting:
      ! 1) https://chem.libretexts.org/Bookshelves/Physical_and_Theoretical_Chemistry_Textbook_Maps/
      !         Advanced_Theoretical_Chemistry_(Simons)/
      !         03%3A_Characteristics_of_Energy_Surfaces/3.02%3A_Normal_Modes_of_Vibration
      ! 2) https://www.cup.uni-muenchen.de/ch/compchem/G98vib.pdf

   do i = 1, n3
      do k = 1, 3
         sum2 = 0.0_wp
         do j = 1, n3
            sum2 = sum2 + dipd(k,j)*(res%hess(j,i)*amass_au(j))
         end do
         trdip(k) = sum2
      end do
      res%dipt(i) = autokmmol*(trdip(1)**2+trdip(2)**2+trdip(3)**2)
   end do
   ! Raman activities (for intensities, see "write_tm_vibspectrum")
   if (set%elprop == p_elprop_alpha) then
      do i = 1, n3
         do k = 1,6
            sum2 = 0.0_wp
            do j = 1, n3
               sum2 = sum2 + (res%hess(j,i)*amass_au(j))*dalphadr(k,j)
            enddo
            dalphadq(k,i) = sum2
         enddo
         asq = (dalphadq(1,i)+dalphadq(3,i)+dalphadq(6,i))**2 / 9.0_wp
         gamsq = ( (dalphadq(1,i)-dalphadq(3,i))**2 + (dalphadq(3,i)-dalphadq(6,i))**2 + (dalphadq(6,i)-dalphadq(1,i))**2 &
            & + 6.0_wp*(dalphadq(2,i)**2 + dalphadq(5,i)**2 + dalphadq(4,i)**2) )*0.5_wp
         res%polt(i) = (45.0_wp*asq + 7.0_wp*gamsq)
         res%polt(i) = res%polt(i) * autoaa4byamu()
      enddo
   end if

end subroutine numhess

subroutine numhess_rmsd( &
      & env,mol,hbias)
   use xtb_mctc_accuracy, only : wp
   use xtb_mctc_convert

!! ========================================================================
!  type definitions
   use xtb_type_environment
   use xtb_type_molecule
   use xtb_type_restart
   use xtb_type_calculator
   use xtb_type_data

   use xtb_setparam
   use xtb_splitparam
   use xtb_fixparam
   use xtb_metadynamic

   implicit none
   !> Dummy
   type(TEnvironment), intent(inout) :: env
   type(TMolecule), intent(inout) :: mol
   real(wp),intent(inout)         :: hbias(mol%n*3,mol%n*3)
   !> Stack
   type(TMolecule) :: tmol
   real(wp) :: ebias
   real(wp) :: step,step2
   integer  :: n3,i,j,k,ic,jc,ia,ja,ii,jj,a,b
   real(wp),allocatable :: gr(:,:)
   real(wp),allocatable :: gl(:,:)
   real(wp),allocatable :: xyzsave(:,:)

   n3=3*mol%n

   allocate(gr(3,mol%n),gl(3,mol%n),xyzsave(3,mol%n))

   xyzsave = mol%xyz

   ! step length
   step=0.0001_wp
   step=set%step_hess
   step2=0.5_wp/step

!! ========================================================================
!  RMSD part -----------------------------------------------------------

   do ia = 1, mol%n
      do ic = 1, 3
         ii = (ia-1)*3+ic

         call tmol%copy(mol)
         tmol%xyz(ic,ia)=xyzsave(ic,ia)+step

         gr = 0.0_wp
         ebias = 0.0_wp
         call metadynamic(metaset,tmol%n,tmol%at,tmol%xyz,ebias,gr)

         call tmol%copy(mol)
         tmol%xyz(ic,ia)=xyzsave(ic,ia)-step

         gl = 0.0_wp
         ebias = 0.0_wp
         call metadynamic(metaset,tmol%n,tmol%at,tmol%xyz,ebias,gl)

         tmol%xyz(ic,ia)=xyzsave(ic,ia)

         do ja= 1, mol%n
            do jc = 1, 3
               jj = (ja-1)*3 + jc
               hbias(ii,jj) =(gr(jc,ja) - gl(jc,ja)) * step2
            enddo
         enddo

         call tmol%deallocate
      enddo

   end do

!  RMSD done -----------------------------------------------------------
!! ========================================================================

end subroutine numhess_rmsd

!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

subroutine distort(mol,freq,u)
   use xtb_mctc_accuracy, only : wp
   use xtb_mctc_filetypes, only : generateFileName
   use xtb_type_molecule
   use xtb_io_writer, only : writeMolecule
   use xtb_setparam, only : set
   implicit none
   type(TMolecule), intent(inout) :: mol
   real(wp) u(:,:),freq(:)

   integer n3,i,imag,jj,ja,jc,ich
   real(wp) f,thr
   real(wp), allocatable :: xyz2(:,:)
   character(len=:), allocatable :: fname

   xyz2 = mol%xyz

   n3=3*len(mol)
   ! cut-off for what is considered to be imag
   thr=abs(set%imagmin_hess)

   imag=0
   do i=1,n3
      if(freq(i).lt.0.and.abs(freq(i)).gt.thr)then
         imag=imag+1
      endif
   enddo
   if(imag.eq.0) return
   write(*,'(''imag cut-off (cm-1) :'',f8.2)') thr
   if(imag.eq.1) &
      & write(*,*) 'found ',imag,' significant imaginary frequency'
   if(imag.gt.1) &
      & write(*,*) 'found ',imag,' significant imaginary frequencies'

   ! magnitude of distortion
   f=0.5/float(imag)

   do i=1,n3
      if(freq(i).lt.0.and.abs(freq(i)).gt.thr)then
         do ja=1,len(mol)
            do jc=1,3
               jj = (ja-1)*3 + jc
               mol%xyz(jc,ja)=mol%xyz(jc,ja)+f*u(jj,i)
            enddo
         enddo
      endif
   enddo

   call generateFileName(fname, 'xtbhess', '', mol%ftype)
   write(*,*) 'writing imag mode distorted coords to '//fname
   write(*,*) 'for further optimization.'
   call open_file(ich, fname, 'w')
   call writeMolecule(mol, ich)
   call close_file(ich)

   mol%xyz = xyz2

end subroutine distort

!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

!> Remove the shift of the RMSD bias from the frequencies of a single-point Hessian (SPH).
!> The damping constant alp2 and the cutoff for zero modes are force constants per amu. The
!> caller gives the factor that converts its mass-weighted Hessians to these units. With atomic
!> units and no conversion alp2 dominates, and most of the bias shift stays in the frequencies.
subroutine rescale_freq(n3,fc_to_amu,htb,hess,hbias,freq,fc_tb,fc_bias,freq_scal)
   use xtb_mctc_blas
   implicit none
   integer, intent(in) :: n3
   !> amutoau for Hessians mass-weighted in atomic units, 1 for amu
   real(wp),intent(in) :: fc_to_amu
   !> Mass-weighted Hessian without the bias
   real(wp),intent(in) :: htb (n3,n3)
   !> Normal modes of the biased Hessian
   real(wp),intent(in) :: hess(n3,n3)
   !> Mass-weighted Hessian of the bias
   real(wp),intent(in) :: hbias(n3,n3)
   !> Eigenvalues of the biased Hessian
   real(wp),intent(in) :: freq(n3)
   !> Force constants of the modes per amu
   real(wp), intent(out) :: fc_tb(n3),fc_bias(n3)
   real(wp), intent(out) :: freq_scal(n3) 
   real(wp),allocatable :: v(:)
   real(wp),allocatable :: fc_tmp(:)
   real(wp), parameter :: alp1=1.27_wp, alp2=1.5e-4_wp
   integer :: j
   
   allocate(fc_tmp(n3),v(n3))
   ! calculate fc_tb and fc_bias
   do j=1,n3
      v(1:n3) = hess(1:n3,j) ! modes
      call mctc_gemv(htb,v,fc_tmp)
      fc_tb(j) = fc_to_amu*mctc_dot(v,fc_tmp)
      call mctc_gemv(hbias,v,fc_tmp)
      fc_bias(j) = fc_to_amu*mctc_dot(v,fc_tmp)
      if (abs(fc_to_amu*freq(j)) .gt. 1.0e-6_wp) then
         freq_scal(j) = sqrt( (fc_tb(j)+alp2) / ( (fc_tb(j)+alp2) +  alp1*fc_bias(j) ) )
         if (fc_tb(j) .lt. 0.0_wp .and. fc_bias(j) .ne. 0.0_wp) then
            freq_scal(j) = -sqrt( (abs(fc_tb(j))+alp2) / ( (abs(fc_tb(j))+alp2) + alp1*fc_bias(j) ) )
         end if
      else
         freq_scal(j) = 1.0_wp   
      end if
   end do
end subroutine rescale_freq
   

!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

!cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

pure subroutine sortind(nvar,edum)
   implicit none
   integer, intent(in)    :: nvar
   real(wp),intent(inout) :: edum(nvar)
   integer  :: ii,k,i,j
   real(wp) :: pp

   do ii = 2, nvar
      i = ii - 1
      k = i
      pp= edum(i)
      do j = ii, nvar
         if (edum(j) .gt. pp) cycle
         k = j
         pp= edum(j)
      enddo
      if (k .eq. i) cycle
      edum(k) = edum(i)
      edum(i) = pp
   enddo

end subroutine sortind

end module xtb_hessian
