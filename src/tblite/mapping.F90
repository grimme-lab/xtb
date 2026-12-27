#ifndef WITH_TBLITE
#define WITH_TBLITE 0
#endif

module xtb_tblite_mapping
   
   use xtb_type_environment, only: TEnvironment
   use xtb_type_restart, only: TRestart
   use xtb_type_data, only: scc_results
   use xtb_type_molecule, only: TMolecule
   use xtb_mctc_accuracy, only: wp   
   use mctc_io_convert, only: autoev
   use xtb_type_wavefunction, only: TWavefunction

#if WITH_TBLITE
   use tblite_basis_type, only: basis_type
#endif
   implicit none
   private
   public :: convert_tblite_to_results

#if WITH_TBLITE
   public :: convert_tblite_to_wfn
   interface assignment(=)
      module procedure :: from_tblite_wfn
      module procedure :: from_tblite_basis
      module procedure :: from_struc
   end interface assignment(=)
#endif
contains

#if WITH_TBLITE
!> convert tblite wavefunction to xtb wavefunction
subroutine convert_tblite_to_wfn(env, bas, mol, chk, wbo, ptb)

   !> computational environment
   type(TEnvironment), intent(inout) :: env

   !> basis set
   type(basis_type), intent(in) :: bas
   
   !> molecular structure
   type(TMolecule), intent(in) :: mol

   !> restart data
   type(TRestart), intent(inout) :: chk

   !> wiberg bond orders
   real(wp), optional, intent(in) :: wbo(:,:,:)

   !> PTB stores total occupation in focc(:, 1) rather than alpha/beta channels
   logical, optional, intent(in) :: ptb

   call chk%wfn%allocate(mol%n, bas%nsh, bas%nao)

   ! assignment interfaces !
   chk%wfn = chk%tblite
   chk%wfn = bas
   chk%wfn = mol

   if (present(ptb)) then
      if (ptb) then
         chk%wfn%focca = chk%tblite%focc(:, 1)
         chk%wfn%foccb = 0.0_wp
         chk%wfn%focc(:) = chk%tblite%focc(:, 1)
      end if
   end if

   if (present(wbo)) chk%wfn%wbo = wbo(:,:,1) ! only 

end subroutine convert_tblite_to_wfn
#endif

!> convert tblite results to xtb results
subroutine convert_tblite_to_results(results, mol, chk, energy, converged, &
      & gradient, sc_disp)

   !> scc results
   type(scc_results), intent(inout) :: results

   !> molecular structure
   type(TMolecule), intent(in) :: mol

   !> restart data
   type(TRestart), intent(in) :: chk

   !> SCC energy
   real(wp), intent(in) :: energy

   !> convergence flag
   logical, intent(in) :: converged

   !> (analytical) gradients
   real(wp), optional, intent(in) :: gradient(:,:)

   !> whether dispersion belongs to the SCC energy (e.g. GFN2-xTB / D4)
   logical, optional, intent(in) :: sc_disp

   integer :: homo
#if WITH_TBLITE
   real(wp) :: e_eht, e_ts
   real(wp), allocatable :: e_part(:)
   logical :: include_disp_in_elec
#endif

   results%e_total = energy
   results%converged = converged

#if WITH_TBLITE
   
   ! do not overwrite dipole moments, if calculated (PTB case) ! 
   if (all(results%dipole == 0.0_wp)) then
      results%dipole = sum(chk%tblite%dpat(:, :, 1), 2) + matmul(mol%xyz, chk%tblite%qat(: ,1))
   endif

   ! we need to find the HOMO/LUMO first
   homo = merge(chk%tblite%nel(1)+1, chk%tblite%nel(1), &
      & mod(chk%tblite%nel(1), 1.0_wp) > 0.5_wp)
   ! The gap is undefined without occupied or virtual orbitals
   if (homo > 0 .and. homo < size(chk%tblite%emo, 1)) then
      results%hl_gap = (chk%tblite%emo(homo + 1, 1) - chk%tblite%emo(homo, 1)) * autoev
   else
      results%hl_gap = 0.0_wp
   end if

   if (allocated(results%tblite_results%dict)) then
      associate(dict => results%tblite_results%dict)
         if (dict%get_index("E_tot") > 0) then
            e_eht = 0.0_wp
            e_ts = 0.0_wp
            results%e_rep = 0.0_wp
            results%e_es = 0.0_wp
            results%e_aes = 0.0_wp
            results%e_axc = 0.0_wp
            results%e_disp = 0.0_wp
            results%e_xb = 0.0_wp
            results%g_born = 0.0_wp
            results%g_sasa = 0.0_wp
            results%g_hb = 0.0_wp
            results%g_shift = 0.0_wp
            results%e_spin = 0.0_wp
            results%e_ext = 0.0_wp

            if (dict%get_index("E_eht") > 0) then
               call dict%get_entry("E_eht", e_part)
               e_eht = sum(e_part)
            end if
            if (dict%get_index("E_ts") > 0) then
               call dict%get_entry("E_ts", e_part)
               e_ts = sum(e_part)
            end if
            if (dict%get_index("E_rep") > 0) then
               call dict%get_entry("E_rep", e_part)
               results%e_rep = sum(e_part)
            end if
            if (dict%get_index("E_ies_ixc") > 0) then
               call dict%get_entry("E_ies_ixc", e_part)
               results%e_es = sum(e_part)
            end if
            if (dict%get_index("E_aes") > 0) then
               call dict%get_entry("E_aes", e_part)
               results%e_aes = sum(e_part)
            end if
            if (dict%get_index("E_axc") > 0) then
               call dict%get_entry("E_axc", e_part)
               results%e_axc = sum(e_part)
            end if
            if (dict%get_index("E_disp2") > 0) then
               call dict%get_entry("E_disp2", e_part)
               results%e_disp = results%e_disp + sum(e_part)
            end if
            if (dict%get_index("E_disp3") > 0) then
               call dict%get_entry("E_disp3", e_part)
               results%e_disp = results%e_disp + sum(e_part)
            end if
            if (dict%get_index("E_hx") > 0) then
               call dict%get_entry("E_hx", e_part)
               results%e_xb = sum(e_part)
            end if
            if (dict%get_index("E_solv_elec") > 0) then
               call dict%get_entry("E_solv_elec", e_part)
               results%g_born = sum(e_part)
            end if
            if (dict%get_index("E_solv_sasa") > 0) then
               call dict%get_entry("E_solv_sasa", e_part)
               results%g_sasa = sum(e_part)
            end if
            if (dict%get_index("E_solv_hb") > 0) then
               call dict%get_entry("E_solv_hb", e_part)
               results%g_hb = sum(e_part)
            end if
            if (dict%get_index("E_solv_shift") > 0) then
               call dict%get_entry("E_solv_shift", e_part)
               results%g_shift = sum(e_part)
            end if
            results%g_solv = results%g_born + results%g_sasa &
               & + results%g_hb + results%g_shift
            if (dict%get_index("E_spin") > 0) then
               call dict%get_entry("E_spin", e_part)
               results%e_spin = sum(e_part)
            end if
            if (dict%get_index("E_efield") > 0) then
               call dict%get_entry("E_efield", e_part)
               results%e_ext = sum(e_part)
            end if

            include_disp_in_elec = .false.
            if (present(sc_disp)) include_disp_in_elec = sc_disp
            results%e_elec = e_eht + e_ts + results%e_es + results%e_aes &
               & + results%e_axc + results%g_solv + results%e_spin &
               & + results%e_ext
            if (include_disp_in_elec) then
               results%e_elec = results%e_elec + results%e_disp
            end if
         end if
      end associate
   end if

#endif

   if (present(gradient)) results%gnorm = norm2(gradient)

end subroutine convert_tblite_to_results


#if WITH_TBLITE

subroutine from_tblite_wfn(wfn, tblite)

   use tblite_wavefunction, only : wavefunction_type
   
   type(TWavefunction), intent(inout) :: wfn 
   type(wavefunction_type), intent(in) :: tblite

   integer :: homo(2)

   ! Need to find the HOMO/LUMO first
   homo(1) = merge(tblite%nel(1)+1, tblite%nel(1), mod(tblite%nel(1), 1.0_wp) > 0.5_wp)
   if (size(tblite%nel, 1) == 2) then
      homo(2) = merge(tblite%nel(2)+1, tblite%nel(2), mod(tblite%nel(2), 1.0_wp) > 0.5_wp)
   else
      homo(2) = homo(1)
   end if

   wfn%dipm = tblite%dpat(:, :, 1)
   wfn%nel = nint(tblite%nocc)
   wfn%P = tblite%density(:, :, 1)
   wfn%q = tblite%qat(:, 1)
   wfn%qsh = tblite%qsh(:, 1)
   wfn%focca = tblite%focc(:, 1)
   if (size(tblite%focc, 2) >= 2) then
      wfn%foccb = tblite%focc(:, 2)
   else
      wfn%foccb = 0.0_wp
   end if
   wfn%focc(:) = wfn%focca + wfn%foccb
   wfn%emo = tblite%emo(:, 1) * autoev
   wfn%C = tblite%coeff(:, :, 1)
   wfn%ihomo = homo(1)
   wfn%ihomoa = homo(1)
   wfn%ihomob = homo(2)
   wfn%qp = tblite%qpat(:, :, 1)

end subroutine from_tblite_wfn

subroutine from_tblite_basis(wfn, bas)

   use tblite_basis_type, only: basis_type
   
   type(TWavefunction), intent(inout) :: wfn
   type(basis_type), intent(in) :: bas
   
   wfn%nshell = bas%nsh
   wfn%nao = bas%nao

end subroutine from_tblite_basis

subroutine from_struc(wfn, mol)

   type(TWavefunction), intent(inout) :: wfn
   type(TMolecule), intent(in) :: mol

   wfn%n = mol%n
   wfn%nopen = mol%uhf

end subroutine from_struc
#endif

#if ! WITH_TBLITE
subroutine feature_not_implemented(env)
   !> Computational environment
   type(TEnvironment), intent(inout) :: env

   call env%error("Compiled without support for tblite library")
end subroutine feature_not_implemented
#endif

end module xtb_tblite_mapping