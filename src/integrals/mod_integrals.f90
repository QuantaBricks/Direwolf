! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! mod_integrals: the sole boundary between the rest of Engine and the

module mod_integrals
implicit none
private
public :: integrals_init
public :: eri_get
public :: integrals_build_coulomb
public :: integrals_build_coulomb_batch
public :: integrals_build_coulomb_df_batch
public :: integrals_build_coulomb_df_batch_c, integrals_build_coulomb_df_batch_c2
public :: integrals_build_exchange_batch
public :: cosx_set_response_mode
public :: cosx_incr_stash
public :: cosx_set_resp_follow_scf
public :: cosx_set_force_kscreen
public :: integrals_build_jk_fused
public :: integrals_build_jk_batch
public :: integrals_build_jk_batch_uhf
public :: jk_fusion_active
public :: integrals_compute_force
public :: integrals_compute_force_exchange_lr
public :: integrals_compute_force_1e
public :: integrals_hessian_1e_shell
public :: integrals_hessian_nuc_atom
public :: integrals_hessian_nuc_atom_raw
public :: integrals_hessian_ecp_atom_raw, integrals_ecp_iprinv_atom
public :: integrals_cphf_2e_density_role
public :: integrals_hessian_2e_direct
public :: integrals_hessian_2e_df_j
public :: integrals_df_j_fock_deriv, integrals_df_j_fock_deriv_occ
public :: hessian_dfj_read_density
public :: integrals_hessian_e2e_fixed_density
public :: integrals_hessian_debug_check2e_direct
public :: integrals_hessian_e1e_fixed_density
public :: integrals_hessian_debug_check1e
public :: integrals_nuc_attraction_deriv, integrals_nuc_deriv_allatoms
public :: integrals_ecp_force
public :: integrals_finalize
public :: integrals_set_accuracy
public :: incr_since_full, incr_full_period
public :: integrals_build_exchange
public :: integrals_build_exchange_cosx
public :: integrals_build_exchange_cosx_batch
public :: integrals_build_exchange_cosx_batch_c, integrals_build_exchange_cosx_batch_cs
public :: integrals_build_exchange_cosx_batch_c2, integrals_build_exchange_cosx_batch_c2g, integrals_build_exchange_cosx_batch_raw
public :: integrals_cosx_resp_cache_clear, integrals_cosx_lr_fuse, cosx_set_bra_kind, cosx_set_resp_grid
public :: cosx_set_resp_relscreen, cosx_set_force_grid
public :: integrals_build_exchange_cosx_lr
public :: integrals_build_exchange_cosx_sr
public :: integrals_force_exchange_cosx
public :: cosx_hess_weight_term
public :: cosx_hess_a_term
public :: cosx_hess_exchange
public :: integrals_build_exchange_lr
public :: integrals_build_exchange_lr_batch
public :: integrals_build_coulomb_df
public :: df_build_coulomb_core
public :: integrals_build_exchange_df
public :: integrals_build_exchange_df_lr
public :: integrals_force_df
public :: integrals_force_df_lr
public :: decide_df_force_mode
public :: df_direct_mode
public :: df_store_release, df_store_restore
public :: direct_mode
public :: hessian_run
public :: mayer_bo
public :: df_force_direct_mode
public :: df_energy_need_gb
public :: df_energy_avail_gb
public :: df_force_need_gb
public :: df_force_avail_gb
public :: engine_use_df, engine_use_df_j, engine_use_df_k, engine_do_force
public :: cosx_promote_md
public :: cosx_force_hi_grid, cosx_all_hi, cosx_all_hi_force, cosx_force_loose, cosx_tail_full
public :: cosx_needs_rebuild
public :: scf_prms_now
public :: near_singular_overlap
public :: engine_puream
public :: norvec_is_identity
public :: engine_df_aux_basis
public :: engine_estimate_only
public :: integrals_estimate_aux_size
public :: nRec
public :: nContsAux
public :: compute_atomic_density
public :: calc_properties, calc_mayer_bond_orders, integrals_dipole_ao, integrals_dipole_pulay
public :: integrals_giao_1e, integrals_nmr_nucleus, integrals_giao_jk, integrals_k_general, integrals_ao_atom
public :: integrals_giao_ri_j, integrals_giao_cosx_k, integrals_giao_charges
public :: resp_charges
public :: engine_harris_guess
public :: cosmo_build_one_tess_matrix
public :: cosmo_fock_batch
public :: cosmo_build_one_tess_matrix_shellderiv
public :: esp_at_grid_batch
public :: cosmo_force_elec_batch
public :: cosmo_hess_elec_batch
public :: esp_at_grid_batch_df

logical :: engine_use_df = .false.
logical :: engine_use_df_j = .false.
logical :: engine_use_df_k = .false.
logical :: engine_do_force = .false.
logical :: cosx_promote_md = .false.
logical :: cosx_force_hi_grid = .false.
logical :: cosx_all_hi = .false.
logical :: cosx_tail_full = .false.
logical :: cosx_all_hi_force = .false.
logical :: cosx_force_loose = .false.
logical :: cosx_needs_rebuild = .true.
real(8) :: scf_prms_now = 0.0d0
logical :: engine_puream = .false.
logical :: norvec_is_identity = .false.
logical :: engine_harris_guess = .true.
character(len=64) :: engine_df_aux_basis = ""
logical :: engine_estimate_only = .false.

integer,allocatable :: atm(:,:)
integer,allocatable :: bas(:,:)
real(8),allocatable :: env(:)
integer             :: nBases = 0
integer,allocatable :: atm_nuc(:,:)
real(8),allocatable :: env_nuc(:)
integer             :: nAtoms_nuc = 0

integer,allocatable :: basECP(:,:)
real(8),allocatable :: envECP(:)
integer             :: necpbas = 0
real(8),allocatable :: NorVEC(:)
real(8),allocatable :: NorVECsph(:)
real(8),allocatable :: TWOEI(:)
integer(8)          :: nRec = 0

logical              :: direct_mode = .false.
logical              :: hessian_run = .false.
real(8), allocatable :: mayer_bo(:,:)

real(8),allocatable :: schwarz_bound(:,:)
real(8),save        :: SCHWARZ_CUTOFF = 1.0d-8
logical :: near_singular_overlap = .false.

real(8) :: density_screen_cutoff = 1.0d-8
real(8),parameter :: DENSITY_SCREEN_SCALE = 1.0d-5
real(8),parameter :: DENSITY_SCREEN_MAX = 1.0d-7

real(8) :: density_screen_cutoff_incr = 1.0d-8
real(8),parameter :: DENSITY_SCREEN_INCR_FLOOR = 1.0d-16
real(8),parameter :: DENSITY_SCREEN_INCR_SCALE = 1.0d-8

real(8),parameter :: DENSITY_SCREEN_INCR_SCALE_J = 1.0d-7
real(8) :: density_screen_cutoff_incr_j = 1.0d-8

integer(8) :: int2e_opt = 0_8

integer(8) :: int2e_opt_lr = 0_8

integer,allocatable :: ao_shell(:)

logical :: coulomb_list_built = .false.
integer,allocatable :: cPK_pq(:),cPK_rs(:)
real(8),allocatable :: cPK_val(:)
integer,allocatable :: cPK_pp(:),cPK_qq(:)
integer(8) :: cPK_n = 0
integer :: coulomb_npairs = 0

logical :: sig_pairs_built = .false.
integer,allocatable :: sig_pair_ishl(:),sig_pair_jshl(:)
integer :: n_sig_pairs = 0

logical :: exchange_list_built = .false.
integer,allocatable :: cK_i(:),cK_j(:),cK_k(:),cK_l(:)
real(8),allocatable :: cK_val(:)
integer(8) :: cK_n = 0

logical :: incr_fock_enabled = .true.
logical :: incr_fock_env_checked = .false.
integer :: incr_full_period = 20
integer :: incr_since_full = 0
logical :: incr_has_prev = .false.
real(8),allocatable :: incr_Ptot_prev(:,:), incr_J_prev(:,:)
real(8),allocatable :: incrf_Da_prev(:,:), incrf_Db_prev(:,:)
real(8),allocatable :: incrf_J_prev(:,:), incrf_Ka_prev(:,:), incrf_Kb_prev(:,:)
logical :: incrf_has_prev = .false.
integer :: incrf_since_full = 0

integer,parameter :: DF_NAUX_PER_L = 10
real(8),parameter :: DF_EXP_LO = 0.5d0, DF_EXP_HI = 2.5d0
logical :: df_built = .false.
integer :: nBasesAux = 0, nContsAux = 0
integer,allocatable :: basDF(:,:)
real(8),allocatable :: envDF(:)
real(8),allocatable :: NorVECAux(:)
real(8),allocatable :: dfB_compact(:,:)
real(8),allocatable :: dfB_compact_LR(:,:)
real(8),allocatable :: df_evec(:,:)
real(8),allocatable :: df_evalinv(:)
logical :: df_metric_chol = .false.
real(8),parameter :: DF_EVAL_FLOOR = 1.0d-8
integer(8) :: int3c2e_opt = 0_8, int2c2e_opt = 0_8
integer(8) :: int3c2e_opt_lr = 0_8
real(8),allocatable :: aux_shell_bound(:)
logical :: df_lr_optimizer_built = .false.
logical :: df_direct_mode = .false.
logical :: df_store_released = .false.
logical :: df_force_direct_mode = .false.
real(8) :: df_energy_need_gb = 0.0d0, df_energy_avail_gb = 0.0d0
real(8) :: df_force_need_gb = 0.0d0, df_force_avail_gb = 0.0d0
real(8),allocatable :: df_direct_Jlocal_pool(:,:,:)
real(8),allocatable :: df_direct_bveclocal_pool(:,:)
logical :: df_direct_pool_built = .false.
logical :: mdj_stale = .true.
real(8),allocatable :: df_direct_cvec_cache(:)
real(8),allocatable :: df_direct_cvec_cache_Ptot(:,:)
logical :: df_direct_cvec_cache_valid = .false.
integer :: df_n_triples = 0
logical :: df_triple_defer = .false.
integer(2),allocatable :: df_triple_ish(:), df_triple_jsh(:), df_triple_ksh(:)
integer,allocatable :: df_shell_ncgto(:), df_shell_offset(:)

logical :: dfK_built = .false.
logical :: df_full_lr_metric_built = .false.
real(8),allocatable :: dfK(:,:,:)
real(8),allocatable :: dfK_compact(:,:)
real(8),allocatable :: dfC_full_compact(:,:)
integer,allocatable :: df_pair_row(:), df_pair_col(:)
integer,allocatable :: df_row_start(:), df_row_count(:)
integer :: df_total_pairs = 0, df_max_row_count = 0
integer,allocatable :: df_pair_mirror(:)
logical :: df_Minvhalf_built = .false.
real(8),allocatable :: df_Minvhalf(:,:)
logical :: df_Minv_full_built = .false.
real(8),allocatable :: df_Minv_full(:,:)

interface
   subroutine openblas_set_num_threads(num_threads) bind(c, name="openblas_set_num_threads")
   use iso_c_binding, only: c_int
   integer(c_int),value :: num_threads
   end subroutine openblas_set_num_threads
end interface

interface
module subroutine integrals_init(info)
use MOL_info
use mod_meminfo, only: get_memory_budget_bytes, get_store_threshold_bytes
    implicit none
    integer :: info
end subroutine integrals_init

module subroutine ensure_int2e_optimizer()
    implicit none
end subroutine ensure_int2e_optimizer

module subroutine integrals_set_accuracy(prms)
    implicit none
    real(8),intent(in) :: prms
end subroutine integrals_set_accuracy

module subroutine compute_schwarz_bounds()
    implicit none
end subroutine compute_schwarz_bounds

module subroutine build_significant_pairs()
    implicit none
end subroutine build_significant_pairs

module real(8) function eri_get(i,j,k,l) result(val)
    implicit none
    integer,intent(in) :: i,j,k,l
end function eri_get

module subroutine integrals_finalize()
    implicit none
end subroutine integrals_finalize

module subroutine Normal(iL,di,bas,nBasis,buf1e,Norfac,nConts)
    implicit none
    integer :: iL,di,nConts,nBasis
    real(8) :: buf1e(di,di)
    integer :: bas(8,nbasis)
    real(8) :: Norfac(nConts)
end subroutine Normal

module integer(8) function INDEX_2E(i,j,k,l)
    implicit none
    integer  ::   i,j,k,l
end function INDEX_2E

module subroutine  store2e(shls,bas,buf2e,TWOEI,di,dj,dk,dl,nConts,nRec,nBases,Norfac)
implicit none
integer :: di, dj, dk, dl, nConts, nBases
integer(8) :: nRec
integer :: shls(4)
integer :: bas(8,nBases)
real(8) :: buf2e(di,dj,dk,dl)
real(8) :: TWOEI(nRec)
real(8) :: Norfac(nConts)
end subroutine store2e

module subroutine  store1e(shls,di,dj,bas,nBases,buf1e,Norfac,nConts,S)
implicit none
integer :: di, dj, nConts,  nBases
integer :: shls(4)
integer :: bas(8,nBases)
real(8) :: S(nConts,nConts)
real(8) :: Norfac(nConts)
real(8) :: buf1e(di,dj)
end subroutine store1e

module subroutine  store1edrv(shls,di,dj,ao_offset,nBases,buf1e,Norfac,nConts,S)
implicit none
integer :: di, dj, nConts,  nBases
integer :: shls(2)
integer :: ao_offset(0:nBases-1)
real(8) :: S(nConts,nConts,3)
real(8) :: Norfac(nConts)
real(8) :: buf1e(di,dj,3)
end subroutine store1edrv

module subroutine  store2edrv(shls,ao_offset,buf2e,dJi,dKa,dKb,Da,Db,di,dj,dk,dl,nConts,nBases,Norfac)
implicit none
integer :: di, dj, dk, dl, nConts, nBases
integer :: shls(4)
integer :: ao_offset(0:nBases-1)
real(8) :: buf2e(di,dj,dk,dl,3)
real(8) :: dJi(nConts,nConts,3),dKa(nConts,nConts,3),dKb(nConts,nConts,3)
real(8) :: Da(nConts,nConts),Db(nConts,nConts)
real(8) :: Norfac(nConts)
end subroutine store2edrv

module subroutine compute_shell_density_bound(nConts, Ptot, dmax_shell)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Ptot(nConts,nConts)
    real(8),intent(out) :: dmax_shell(0:nBases-1,0:nBases-1)
end subroutine compute_shell_density_bound

module subroutine integrals_build_coulomb(nConts, Ptot, J)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Ptot(nConts,nConts)
    real(8),intent(out) :: J(nConts,nConts)
end subroutine integrals_build_coulomb

module subroutine integrals_build_coulomb_batch(nConts, nbatch, Ptot, J)
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Ptot(nConts,nConts,nbatch)
    real(8),intent(out) :: J(nConts,nConts,nbatch)
end subroutine integrals_build_coulomb_batch

module subroutine integrals_build_coulomb_df_batch(nConts, nbatch, Ptot, J)
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Ptot(nConts,nConts,nbatch)
    real(8),intent(out) :: J(nConts,nConts,nbatch)
end subroutine integrals_build_coulomb_df_batch

module subroutine build_coulomb_store_batch(nConts, nbatch, Ptot, J)
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Ptot(nConts,nConts,nbatch)
    real(8),intent(out) :: J(nConts,nConts,nbatch)
end subroutine build_coulomb_store_batch

module subroutine integrals_build_jk_fused(nConts, Ptot, Da, Db, J, Ka, Kb)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Ptot(nConts,nConts)
    real(8),intent(in) :: Da(nConts,nConts), Db(nConts,nConts)
    real(8),intent(out) :: J(nConts,nConts)
    real(8),intent(out) :: Ka(nConts,nConts), Kb(nConts,nConts)
end subroutine integrals_build_jk_fused

module subroutine integrals_build_jk_batch(nConts, nbatch, D, J, K)
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: D(nConts,nConts,nbatch)
    real(8),intent(out) :: J(nConts,nConts,nbatch)
    real(8),intent(out) :: K(nConts,nConts,nbatch)
end subroutine integrals_build_jk_batch

module subroutine integrals_build_jk_batch_uhf(nConts, nbatch, Ptot, Da, Db, J, Ka, Kb)
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Ptot(nConts,nConts,nbatch)
    real(8),intent(in) :: Da(nConts,nConts,nbatch), Db(nConts,nConts,nbatch)
    real(8),intent(out) :: J(nConts,nConts,nbatch)
    real(8),intent(out) :: Ka(nConts,nConts,nbatch), Kb(nConts,nConts,nbatch)
end subroutine integrals_build_jk_batch_uhf

module logical function jk_fusion_active() result(ok)
    implicit none
end function jk_fusion_active

module logical function is_canonical_quartet(e1,e2,e3,e4) result(ok)
    implicit none
    integer,intent(in) :: e1,e2,e3,e4
end function is_canonical_quartet

module subroutine accumulate_quartet_J(e1,e2,e3,e4,val,nConts,Ptot,J)
    implicit none
    integer,intent(in) :: e1,e2,e3,e4,nConts
    real(8),intent(in) :: val
    real(8),intent(in) :: Ptot(nConts,nConts)
    real(8),intent(inout) :: J(nConts,nConts)
end subroutine accumulate_quartet_J

module subroutine expand_quartet_tuples(e1,e2,e3,e4,n_out,idx_out)
    implicit none
    integer,intent(in) :: e1,e2,e3,e4
    integer,intent(out) :: n_out
    integer,intent(out) :: idx_out(4,8)
end subroutine expand_quartet_tuples

module subroutine build_coulomb_pk_list(nConts)
    implicit none
    integer,intent(in) :: nConts
end subroutine build_coulomb_pk_list

module subroutine build_coulomb_store(nConts, Ptot, J)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Ptot(nConts,nConts)
    real(8),intent(out) :: J(nConts,nConts)
end subroutine build_coulomb_store

module subroutine build_coulomb_direct(nConts, nbatch, Ptot, J, is_incremental)
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Ptot(nConts,nConts,nbatch)
    real(8),intent(out) :: J(nConts,nConts,nbatch)
    logical,intent(in),optional :: is_incremental
end subroutine build_coulomb_direct

module subroutine accumulate_quartet_K(e1,e2,e3,e4,val,nConts,D,K)
    implicit none
    integer,intent(in) :: e1,e2,e3,e4,nConts
    real(8),intent(in) :: val
    real(8),intent(in) :: D(nConts,nConts)
    real(8),intent(inout) :: K(nConts,nConts)
end subroutine accumulate_quartet_K

module subroutine integrals_build_exchange(nConts, Da, Db, Ka, Kb)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Da(nConts,nConts), Db(nConts,nConts)
    real(8),intent(out) :: Ka(nConts,nConts), Kb(nConts,nConts)
end subroutine integrals_build_exchange

module subroutine integrals_build_exchange_cosx(nConts, Da, Db, Ka, Kb, need_force)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Da(nConts,nConts), Db(nConts,nConts)
    real(8),intent(out) :: Ka(nConts,nConts), Kb(nConts,nConts)
    logical,intent(in) :: need_force
end subroutine integrals_build_exchange_cosx
module subroutine integrals_build_exchange_cosx_batch(nConts, nd, D, K)
    implicit none
    integer,intent(in) :: nConts, nd
    real(8),intent(in) :: D(nConts,nConts,nd)
    real(8),intent(out) :: K(nConts,nConts,nd)
end subroutine integrals_build_exchange_cosx_batch
module subroutine integrals_build_exchange_cosx_batch_c(nConts, nd, Lf, nop, Co, KC)
    implicit none
    integer,intent(in) :: nConts, nd, nop
    real(8),intent(in) :: Lf(nConts,nop,nd), Co(nConts,nop)
    real(8),intent(out) :: KC(nConts,nop,nd)
end subroutine integrals_build_exchange_cosx_batch_c
module subroutine integrals_build_exchange_cosx_batch_cs(nConts, nd, Lf, nop, Co, zsign, KC)
    implicit none
    integer,intent(in) :: nConts, nd, nop
    real(8),intent(in) :: Lf(nConts,nop,nd), Co(nConts,nop), zsign(nd)
    real(8),intent(out) :: KC(nConts,nop,nd)
end subroutine integrals_build_exchange_cosx_batch_cs
module subroutine integrals_build_exchange_cosx_batch_c2(nConts, nd, Lf, nop, Co, KC, KC2)
    implicit none
    integer,intent(in) :: nConts, nd, nop
    real(8),intent(in) :: Lf(nConts,nop,nd), Co(nConts,nop)
    real(8),intent(out) :: KC(nConts,nop,nd), KC2(nConts,nop,nd)
end subroutine integrals_build_exchange_cosx_batch_c2
module subroutine integrals_build_exchange_cosx_batch_c2g(nConts, nd, L1, L2, nop, Co, KC, KC2)
    implicit none
    integer,intent(in) :: nConts, nd, nop
    real(8),intent(in) :: L1(nConts,nop,nd), L2(nConts,nop,nd), Co(nConts,nop)
    real(8),intent(out) :: KC(nConts,nop,nd), KC2(nConts,nop,nd)
end subroutine integrals_build_exchange_cosx_batch_c2g
module subroutine integrals_build_exchange_cosx_batch_raw(nConts, nd, D, K)
    implicit none
    integer,intent(in) :: nConts, nd
    real(8),intent(in) :: D(nConts,nConts,nd)
    real(8),intent(out) :: K(nConts,nConts,nd)
end subroutine integrals_build_exchange_cosx_batch_raw
module subroutine cosx_set_resp_grid(name)
character(len=*),intent(in) :: name
end subroutine cosx_set_resp_grid

module subroutine cosx_set_resp_relscreen(on)
logical,intent(in) :: on
end subroutine cosx_set_resp_relscreen

module subroutine cosx_set_force_grid(name, nConts, eps, nsph)
character(len=*),intent(in) :: name
integer,intent(in) :: nConts, nsph
real(8),intent(in) :: eps
end subroutine cosx_set_force_grid

module subroutine cosx_set_bra_kind(kind, nd)
integer,intent(in) :: nd, kind(nd)
end subroutine cosx_set_bra_kind

module subroutine integrals_cosx_resp_cache_clear()
    implicit none
end subroutine integrals_cosx_resp_cache_clear
module subroutine integrals_cosx_lr_fuse(omega, c)
    implicit none
    real(8),intent(in) :: omega, c
end subroutine integrals_cosx_lr_fuse

module subroutine cosx_set_force_kscreen(on)
    implicit none
    logical,intent(in) :: on
end subroutine cosx_set_force_kscreen

module subroutine cosx_set_response_mode(on)
    implicit none
    logical,intent(in) :: on
end subroutine cosx_set_response_mode

module subroutine cosx_set_resp_follow_scf(on)
    implicit none
    logical,intent(in) :: on
end subroutine cosx_set_resp_follow_scf

module subroutine cosx_incr_stash(save_it)
    implicit none
    logical,intent(in) :: save_it
end subroutine cosx_incr_stash

module subroutine integrals_build_exchange_cosx_lr(nConts, Da, Db, Ka, Kb)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Da(nConts,nConts), Db(nConts,nConts)
    real(8),intent(out) :: Ka(nConts,nConts), Kb(nConts,nConts)
end subroutine integrals_build_exchange_cosx_lr

module subroutine integrals_build_exchange_cosx_sr(nConts, Da, Db, Ka, Kb)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Da(nConts,nConts), Db(nConts,nConts)
    real(8),intent(out) :: Ka(nConts,nConts), Kb(nConts,nConts)
end subroutine integrals_build_exchange_cosx_sr

module subroutine integrals_force_exchange_cosx(nConts, natoms, Da, Db, RSomega, forceKa, forceKb)
    implicit none
    integer,intent(in) :: nConts, natoms
    real(8),intent(in) :: Da(nConts,nConts), Db(nConts,nConts)
    real(8),intent(in) :: RSomega
    real(8),intent(out) :: forceKa(natoms,3), forceKb(natoms,3)
end subroutine integrals_force_exchange_cosx

module subroutine cosx_hess_weight_term(natoms_in, d2E)
    implicit none
    integer,intent(in) :: natoms_in
    real(8),intent(out) :: d2E(3,natoms_in,3,natoms_in)
end subroutine cosx_hess_weight_term

module subroutine cosx_hess_a_term(natoms_in, d2E_a, d2E_b)
    implicit none
    integer,intent(in) :: natoms_in
    real(8),intent(out) :: d2E_a(3,natoms_in,3,natoms_in), d2E_b(3,natoms_in,3,natoms_in)
end subroutine cosx_hess_a_term

module subroutine cosx_hess_exchange(nConts, natoms, Da, Db, RSomega, d2Ea, d2Eb, Kxa, Kxb, Cocca, Coccb, lrcoef)
    implicit none
    integer,intent(in) :: nConts, natoms
    real(8),intent(in) :: Da(nConts,nConts), Db(nConts,nConts)
    real(8),intent(in) :: RSomega
    real(8),intent(out) :: d2Ea(3,natoms,3,natoms), d2Eb(3,natoms,3,natoms)
    real(8),intent(out),optional :: Kxa(:,:,:,:), Kxb(:,:,:,:)
    real(8),intent(in),optional :: Cocca(:,:), Coccb(:,:)
    real(8),intent(in),optional :: lrcoef
end subroutine cosx_hess_exchange

module subroutine integrals_build_exchange_lr(nConts, Da, Db, Ka, Kb)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Da(nConts,nConts), Db(nConts,nConts)
    real(8),intent(out) :: Ka(nConts,nConts), Kb(nConts,nConts)
end subroutine integrals_build_exchange_lr

module subroutine integrals_build_exchange_lr_batch(nConts, nbatch, Da, Db, Ka, Kb)
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Da(nConts,nConts,nbatch), Db(nConts,nConts,nbatch)
    real(8),intent(out) :: Ka(nConts,nConts,nbatch), Kb(nConts,nConts,nbatch)
end subroutine integrals_build_exchange_lr_batch

module subroutine build_exchange_pk_list(nConts)
    implicit none
    integer,intent(in) :: nConts
end subroutine build_exchange_pk_list

module subroutine unpack_pair(pq,p,q)
    implicit none
    integer,intent(in) :: pq
    integer,intent(out) :: p,q
end subroutine unpack_pair

module subroutine build_exchange_store(nConts, Da, Db, Ka, Kb)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Da(nConts,nConts), Db(nConts,nConts)
    real(8),intent(out) :: Ka(nConts,nConts), Kb(nConts,nConts)
end subroutine build_exchange_store

module subroutine integrals_build_exchange_batch(nConts, nbatch, Da, Db, Ka, Kb)
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Da(nConts,nConts,nbatch), Db(nConts,nConts,nbatch)
    real(8),intent(out) :: Ka(nConts,nConts,nbatch), Kb(nConts,nConts,nbatch)
end subroutine integrals_build_exchange_batch

module subroutine build_exchange_store_batch(nConts, nbatch, Da, Db, Ka, Kb)
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Da(nConts,nConts,nbatch), Db(nConts,nConts,nbatch)
    real(8),intent(out) :: Ka(nConts,nConts,nbatch), Kb(nConts,nConts,nbatch)
end subroutine build_exchange_store_batch

module subroutine build_exchange_direct(nConts, nbatch, Da, Db, Ka, Kb)
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Da(nConts,nConts,nbatch), Db(nConts,nConts,nbatch)
    real(8),intent(out) :: Ka(nConts,nConts,nbatch), Kb(nConts,nConts,nbatch)
end subroutine build_exchange_direct

module subroutine ensure_int2e_optimizer_lr()
    implicit none
end subroutine ensure_int2e_optimizer_lr

module subroutine build_exchange_lr_direct(nConts, nbatch, Da, Db, Ka, Kb)
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Da(nConts,nConts,nbatch), Db(nConts,nConts,nbatch)
    real(8),intent(out) :: Ka(nConts,nConts,nbatch), Kb(nConts,nConts,nbatch)
end subroutine build_exchange_lr_direct

module subroutine integrals_compute_force(nConts, Pa, Pb, dS, dHcore, dJi, dKa, dKb, g2e, gw)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Pa(nConts,nConts), Pb(nConts,nConts)
    real(8),intent(out) :: dS(nConts,nConts,3), dHcore(nConts,nConts,3)
    real(8),intent(out) :: dJi(nConts,nConts,3), dKa(nConts,nConts,3), dKb(nConts,nConts,3)
    real(8),intent(out),optional :: g2e(:,:,:)
    real(8),intent(in),optional :: gw(2)
end subroutine integrals_compute_force

module subroutine integrals_compute_force_exchange_lr(nConts, Pa, Pb, dKa_lr, dKb_lr)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Pa(nConts,nConts), Pb(nConts,nConts)
    real(8),intent(out) :: dKa_lr(nConts,nConts,3), dKb_lr(nConts,nConts,3)
end subroutine integrals_compute_force_exchange_lr

module subroutine integrals_compute_force_1e(nConts, dS, dHcore)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(out) :: dS(nConts,nConts,3), dHcore(nConts,nConts,3)
end subroutine integrals_compute_force_1e

module subroutine integrals_nuc_deriv_allatoms(nConts, natoms_in, Ptot, force_out)
implicit none
integer,intent(in) :: nConts, natoms_in
real(8),intent(in) :: Ptot(nConts,nConts)
real(8),intent(out) :: force_out(natoms_in,3)
end subroutine integrals_nuc_deriv_allatoms

module subroutine integrals_nuc_attraction_deriv(coor_bohr, nConts, Dr)
    implicit none
    real(8),intent(in) :: coor_bohr(3)
    integer,intent(in) :: nConts
    real(8),intent(out) :: Dr(nConts,nConts,3)
end subroutine integrals_nuc_attraction_deriv

module subroutine integrals_ecp_force(nConts_in, natoms_in, Ptot, ecpForce)
use MOL_info
implicit none
    integer,intent(in) :: nConts_in, natoms_in
    real(8),intent(in) :: Ptot(nConts_in,nConts_in)
    real(8),intent(out) :: ecpForce(natoms_in,3)
end subroutine integrals_ecp_force

module subroutine integrals_hessian_1e_shell(nConts, s1aa, s1ab, h1aa, h1ab)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(out) :: s1aa(nConts,nConts,9), s1ab(nConts,nConts,9)
    real(8),intent(out) :: h1aa(nConts,nConts,9), h1ab(nConts,nConts,9)
end subroutine integrals_hessian_1e_shell

module subroutine integrals_hessian_nuc_atom(coor_bohr, nConts, CC, CB, CK)
    implicit none
    real(8),intent(in) :: coor_bohr(3)
    integer,intent(in) :: nConts
    real(8),intent(out) :: CC(nConts,nConts,9), CB(nConts,nConts,9), CK(nConts,nConts,9)
end subroutine integrals_hessian_nuc_atom

module subroutine integrals_hessian_ecp_atom_raw(iatm, nConts, AAe, ABe, has)
implicit none
integer,intent(in) :: iatm, nConts
real(8),intent(out) :: AAe(nConts,nConts,9), ABe(nConts,nConts,9)
logical,intent(out) :: has
end subroutine integrals_hessian_ecp_atom_raw
module subroutine integrals_ecp_iprinv_atom(iatm, nConts, Ecp, has)
implicit none
integer,intent(in) :: iatm, nConts
real(8),intent(out) :: Ecp(nConts,nConts,3)
logical,intent(out) :: has
end subroutine integrals_ecp_iprinv_atom
module subroutine integrals_hessian_nuc_atom_raw(coor_bohr, nConts, AA, AB)
    implicit none
    real(8),intent(in) :: coor_bohr(3)
    integer,intent(in) :: nConts
    real(8),intent(out) :: AA(nConts,nConts,9), AB(nConts,nConts,9)
end subroutine integrals_hessian_nuc_atom_raw

module subroutine integrals_cphf_2e_density_role(nConts, iatom, Pa, Pb, dJ2, dK2, dK2b, omega)
    implicit none
    integer,intent(in) :: nConts, iatom
    real(8),intent(in) :: Pa(nConts,nConts), Pb(nConts,nConts)
    real(8),intent(out) :: dJ2(nConts,nConts,3), dK2(nConts,nConts,3)
    real(8),intent(out),optional :: dK2b(nConts,nConts,3)
    real(8),intent(in),optional :: omega
end subroutine integrals_cphf_2e_density_role

module subroutine integrals_hessian_2e_direct(nConts, natoms, Pa, Pb, HF_exchange_frac, d2E_2e, omega)
    implicit none
    integer,intent(in) :: nConts, natoms
    real(8),intent(in) :: Pa(nConts,nConts), Pb(nConts,nConts)
    real(8),intent(in) :: HF_exchange_frac
    real(8),intent(out) :: d2E_2e(3,natoms,3,natoms)
    real(8),intent(in),optional :: omega
end subroutine integrals_hessian_2e_direct

module subroutine integrals_hessian_2e_df_j(nConts, natoms, Ptot, d2E)
    implicit none
    integer,intent(in) :: nConts, natoms
    real(8),intent(in) :: Ptot(nConts,nConts)
    real(8),intent(out) :: d2E(3,natoms,3,natoms)
end subroutine integrals_hessian_2e_df_j
module subroutine integrals_df_j_fock_deriv(nConts, natoms, Ptot, Jx)
    implicit none
    integer,intent(in) :: nConts, natoms
    real(8),intent(in) :: Ptot(nConts,nConts)
    real(8),intent(out) :: Jx(nConts,nConts,3,natoms)
end subroutine integrals_df_j_fock_deriv
module subroutine integrals_df_j_fock_deriv_occ(nConts, natoms, Ptot, nocc, Cocc, JxC)
    implicit none
    integer,intent(in) :: nConts, natoms, nocc
    real(8),intent(in) :: Ptot(nConts,nConts), Cocc(nConts,nocc)
    real(8),intent(out) :: JxC(nConts,nocc,3,natoms)
end subroutine integrals_df_j_fock_deriv_occ

module subroutine hessian_dfj_read_density(nConts, fname, P)
    implicit none
    integer,intent(in) :: nConts
    character(len=*),intent(in) :: fname
    real(8),intent(out) :: P(nConts,nConts)
end subroutine hessian_dfj_read_density

module subroutine integrals_hessian_e2e_fixed_density(nConts, Pa, Pb, HF_exchange_frac, Eout)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Pa(nConts,nConts), Pb(nConts,nConts)
    real(8),intent(in) :: HF_exchange_frac
    real(8),intent(out) :: Eout
end subroutine integrals_hessian_e2e_fixed_density

module subroutine integrals_hessian_debug_check2e_direct(nConts, natoms, Pa, Pb, HF_exchange_frac)
    implicit none
    integer,intent(in) :: nConts, natoms
    real(8),intent(in) :: Pa(nConts,nConts), Pb(nConts,nConts)
    real(8),intent(in) :: HF_exchange_frac
end subroutine integrals_hessian_debug_check2e_direct

module subroutine integrals_hessian_e1e_fixed_density(nConts, Ptot, Wtot, Eout)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Ptot(nConts,nConts), Wtot(nConts,nConts)
    real(8),intent(out) :: Eout
end subroutine integrals_hessian_e1e_fixed_density

module subroutine integrals_hessian_debug_check1e(nConts, natoms, Ptot, Wtot)
    implicit none
    integer,intent(in) :: nConts, natoms
    real(8),intent(in) :: Ptot(nConts,nConts), Wtot(nConts,nConts)
end subroutine integrals_hessian_debug_check1e

module subroutine build_df_aux_basis()
use MOL_info
implicit none
end subroutine build_df_aux_basis

module subroutine build_df_aux_basis_fromfile(auxname)
use MOL_info
implicit none
character(len=*),intent(in) :: auxname
end subroutine build_df_aux_basis_fromfile

module subroutine build_df_integrals()
use MOL_info
use mod_meminfo, only: get_memory_budget_bytes, get_store_threshold_bytes
implicit none
end subroutine build_df_integrals

module subroutine build_df_integrals_lr()
use MOL_info
implicit none
end subroutine build_df_integrals_lr

module subroutine integrals_estimate_aux_size()
implicit none
end subroutine integrals_estimate_aux_size

module subroutine integrals_build_coulomb_df(nConts_in, Ptot, J)
implicit none
integer,intent(in) :: nConts_in
real(8),intent(in) :: Ptot(nConts_in,nConts_in)
real(8),intent(out) :: J(nConts_in,nConts_in)
end subroutine integrals_build_coulomb_df

module subroutine df_build_coulomb_core(nConts_in, Ptot, J, incremental_call)
implicit none
integer,intent(in) :: nConts_in
real(8),intent(in) :: Ptot(nConts_in,nConts_in)
real(8),intent(out) :: J(nConts_in,nConts_in)
logical,intent(in),optional :: incremental_call
end subroutine df_build_coulomb_core

module subroutine build_df_triple_list()
implicit none
end subroutine build_df_triple_list

module subroutine df_build_coulomb_direct(nConts_in, Ptot, J, incremental_call)
use MOL_info
use mod_profile, only: prof_start, prof_stop
implicit none
integer,intent(in) :: nConts_in
real(8),intent(in) :: Ptot(nConts_in,nConts_in)
real(8),intent(out) :: J(nConts_in,nConts_in)
logical,intent(in),optional :: incremental_call
end subroutine df_build_coulomb_direct
module subroutine integrals_build_coulomb_df_batch_c(nConts, nb, Lf, nop, Co, JC)
implicit none
integer,intent(in) :: nConts, nb, nop
real(8),intent(in) :: Lf(nConts,nop,nb), Co(nConts,nop)
real(8),intent(out) :: JC(nConts,nop,nb)
end subroutine integrals_build_coulomb_df_batch_c
module subroutine integrals_build_coulomb_df_batch_c2(nConts, nb, La, noa, Ca, JCa, Lb, nob, Cb, JCb)
implicit none
integer,intent(in) :: nConts, nb, noa, nob
real(8),intent(in) :: La(nConts,noa,nb), Ca(nConts,noa), Lb(nConts,nob,nb), Cb(nConts,nob)
real(8),intent(out) :: JCa(nConts,noa,nb), JCb(nConts,nob,nb)
end subroutine integrals_build_coulomb_df_batch_c2
module subroutine df_build_coulomb_direct_batch(nConts_in, nb, Ptot, J)
implicit none
integer,intent(in) :: nConts_in, nb
real(8),intent(in) :: Ptot(nConts_in,nConts_in,nb)
real(8),intent(out) :: J(nConts_in,nConts_in,nb)
end subroutine df_build_coulomb_direct_batch
module subroutine df_build_coulomb_direct_batch_c(nConts_in, nb, Lf, nop, Co, JC)
implicit none
integer,intent(in) :: nConts_in, nb, nop
real(8),intent(in) :: Lf(nConts_in,nop,nb), Co(nConts_in,nop)
real(8),intent(out) :: JC(nConts_in,nop,nb)
end subroutine df_build_coulomb_direct_batch_c
module subroutine df_build_coulomb_direct_batch_c2(nConts_in, nb, Lf, nop1, Co, JC, Lf2, nop2, Co2, JC2)
implicit none
integer,intent(in) :: nConts_in, nb, nop1, nop2
real(8),intent(in) :: Lf(nConts_in,nop1,nb), Co(nConts_in,nop1), Lf2(nConts_in,nop2,nb), Co2(nConts_in,nop2)
real(8),intent(out) :: JC(nConts_in,nop1,nb), JC2(nConts_in,nop2,nb)
end subroutine df_build_coulomb_direct_batch_c2
module subroutine df_mdj_hess_b1(nConts_in, natoms_in, Ptot, own, nth, bvec, bx, ok)
implicit none
integer,intent(in) :: nConts_in, natoms_in, nth
real(8),intent(in) :: Ptot(nConts_in,nConts_in)
integer,intent(in) :: own(0:nBases-1,0:nBases-1)
real(8),intent(out) :: bvec(nContsAux), bx(natoms_in,3,nContsAux)
logical,intent(out) :: ok
end subroutine df_mdj_hess_b1
module subroutine df_mdj_hess_pass3(nConts_in, natoms_in, Ptot, cvec, own, nth, d2E_t, ok)
implicit none
integer,intent(in) :: nConts_in, natoms_in, nth
real(8),intent(in) :: Ptot(nConts_in,nConts_in), cvec(nContsAux)
integer,intent(in) :: own(0:nBases-1,0:nBases-1)
real(8),intent(inout) :: d2E_t(3,natoms_in,3,natoms_in,nth)
logical,intent(out) :: ok
end subroutine df_mdj_hess_pass3
module subroutine df_mdj_jx_prepare(cvec, H, ok)
implicit none
real(8),intent(in) :: cvec(nContsAux)
real(8),allocatable,intent(out) :: H(:)
logical,intent(out) :: ok
end subroutine df_mdj_jx_prepare
module subroutine df_mdj_jx_pair(ish, jsh, H, nat, SA, SB, nK, Klist, SK)
implicit none
integer,intent(in) :: ish, jsh, nat
real(8),intent(in) :: H(*)
real(8),intent(out) :: SA(*), SB(*), SK(*)
integer,intent(out) :: nK, Klist(nat)
end subroutine df_mdj_jx_pair
module subroutine df_mdj_force_j(nConts_in, Ptot, natoms_in, force3c, cvec, ok)
implicit none
integer,intent(in) :: nConts_in, natoms_in
real(8),intent(in) :: Ptot(nConts_in,nConts_in)
real(8),intent(inout) :: force3c(natoms_in,3)
real(8),intent(out) :: cvec(*)
logical,intent(out) :: ok
end subroutine df_mdj_force_j

module subroutine ensure_df_built()
implicit none
end subroutine ensure_df_built

module subroutine df_store_release()
implicit none
end subroutine df_store_release

module subroutine df_store_restore()
implicit none
end subroutine df_store_restore

module subroutine df_ensure_pair_tables()
implicit none
end subroutine df_ensure_pair_tables

module subroutine df_fill_store_tensor(B)
implicit none
real(8),intent(out) :: B(df_total_pairs,nContsAux)
end subroutine df_fill_store_tensor

module subroutine build_df_metric_invhalf()
implicit none
end subroutine build_df_metric_invhalf

module subroutine build_df_exchange_metric()
implicit none
end subroutine build_df_exchange_metric

module subroutine build_df_exchange_metric_full_lr()
implicit none
end subroutine build_df_exchange_metric_full_lr

module subroutine integrals_build_exchange_df(nConts_in, Ca, nOccA, Cb, nOccB, Ka, Kb)
implicit none
integer,intent(in) :: nConts_in, nOccA, nOccB
real(8),intent(in) :: Ca(nConts_in,nConts_in), Cb(nConts_in,nConts_in)
real(8),intent(out) :: Ka(nConts_in,nConts_in), Kb(nConts_in,nConts_in)
end subroutine integrals_build_exchange_df

module subroutine integrals_build_exchange_df_lr(nConts_in, Ca, nOccA, Cb, nOccB, Ka, Kb)
implicit none
integer,intent(in) :: nConts_in, nOccA, nOccB
real(8),intent(in) :: Ca(nConts_in,nConts_in), Cb(nConts_in,nConts_in)
real(8),intent(out) :: Ka(nConts_in,nConts_in), Kb(nConts_in,nConts_in)
end subroutine integrals_build_exchange_df_lr

module subroutine df_build_exchange_direct(nConts_in, Ca, nOccA, Cb, nOccB, Ka, Kb)
use MOL_info
use mod_profile, only: prof_start, prof_stop
implicit none
integer,intent(in) :: nConts_in, nOccA, nOccB
real(8),intent(in) :: Ca(nConts_in,nConts_in), Cb(nConts_in,nConts_in)
real(8),intent(out) :: Ka(nConts_in,nConts_in), Kb(nConts_in,nConts_in)
end subroutine df_build_exchange_direct

module subroutine df_build_exchange_direct_lr(nConts_in, Ca, nOccA, Cb, nOccB, Ka, Kb)
use MOL_info
use mod_profile, only: prof_start, prof_stop
implicit none
integer,intent(in) :: nConts_in, nOccA, nOccB
real(8),intent(in) :: Ca(nConts_in,nConts_in), Cb(nConts_in,nConts_in)
real(8),intent(out) :: Ka(nConts_in,nConts_in), Kb(nConts_in,nConts_in)
end subroutine df_build_exchange_direct_lr

module subroutine build_df_minv_full()
implicit none
end subroutine build_df_minv_full

module subroutine ensure_df_lr_optimizer_built()
implicit none
end subroutine ensure_df_lr_optimizer_built

module subroutine integrals_force_df(nConts_in, natoms_in, Pa, Pb, Ca, nOccA, Cb, nOccB, &
                                      force_J, force_Ka, force_Kb, need_k)
implicit none
integer,intent(in) :: nConts_in, natoms_in, nOccA, nOccB
real(8),intent(in) :: Pa(nConts_in,nConts_in), Pb(nConts_in,nConts_in)
real(8),intent(in) :: Ca(nConts_in,nConts_in), Cb(nConts_in,nConts_in)
real(8),intent(out) :: force_J(natoms_in,3), force_Ka(natoms_in,3), force_Kb(natoms_in,3)
logical,intent(in) :: need_k
end subroutine integrals_force_df

module subroutine integrals_force_df_lr(nConts_in, natoms_in, Ca, nOccA, Cb, nOccB, &
                                         force_Ka_lr, force_Kb_lr)
implicit none
integer,intent(in) :: nConts_in, natoms_in, nOccA, nOccB
real(8),intent(in) :: Ca(nConts_in,nConts_in), Cb(nConts_in,nConts_in)
real(8),intent(out) :: force_Ka_lr(natoms_in,3), force_Kb_lr(natoms_in,3)
end subroutine integrals_force_df_lr

module subroutine df_force_2c2e_contract(nT, W, natoms_in, force_out)
implicit none
integer,intent(in) :: natoms_in, nT
real(8),intent(in) :: W(nContsAux,nContsAux,nT)
real(8),intent(inout) :: force_out(natoms_in,3,nT)
end subroutine df_force_2c2e_contract

module subroutine integrals_force_df_direct_J(nConts_in, natoms_in, Ptot, force_J)
implicit none
integer,intent(in) :: nConts_in, natoms_in
real(8),intent(in) :: Ptot(nConts_in,nConts_in)
real(8),intent(out) :: force_J(natoms_in,3)
end subroutine integrals_force_df_direct_J

module subroutine integrals_force_df_direct_JK(nConts_in, natoms_in, Pa, Pb, Ca, nOccA, Cb, nOccB, &
                                                force_J, force_Ka, force_Kb)
implicit none
integer,intent(in) :: nConts_in, natoms_in, nOccA, nOccB
real(8),intent(in) :: Pa(nConts_in,nConts_in), Pb(nConts_in,nConts_in)
real(8),intent(in) :: Ca(nConts_in,nConts_in), Cb(nConts_in,nConts_in)
real(8),intent(out) :: force_J(natoms_in,3), force_Ka(natoms_in,3), force_Kb(natoms_in,3)
end subroutine integrals_force_df_direct_JK

module subroutine decide_df_force_mode()
implicit none
end subroutine decide_df_force_mode

module subroutine compute_atomic_density(ia, closed_pairing, Pa_atom, Pb_atom, ok)
implicit none
integer,intent(in) :: ia
logical,intent(in) :: closed_pairing
real(8),allocatable,intent(out) :: Pa_atom(:,:), Pb_atom(:,:)
logical,intent(out) :: ok
end subroutine compute_atomic_density

module subroutine calc_mayer_bond_orders(Natoms_in)
implicit none
integer,intent(in) :: Natoms_in
end subroutine calc_mayer_bond_orders

module subroutine calc_properties(Natoms_in, MLcharge_out, RESPcharge_in)
implicit none
integer,intent(in) :: Natoms_in
real(8),intent(out) :: MLcharge_out(Natoms_in)
real(8),intent(in),optional :: RESPcharge_in(Natoms_in)
end subroutine calc_properties

module subroutine resp_charges(Natoms_in, RESPcharge_out)
implicit none
integer,intent(in) :: Natoms_in
real(8),intent(out) :: RESPcharge_out(Natoms_in)
end subroutine resp_charges

module subroutine cosmo_build_one_tess_matrix(tess_pos_bohr, Bk)
implicit none
real(8),intent(in) :: tess_pos_bohr(3)
real(8),intent(out) :: Bk(:,:)
end subroutine cosmo_build_one_tess_matrix

module subroutine esp_at_grid_batch(npts, grid_bohr, Ptot, V_elec)
implicit none
integer,intent(in) :: npts
real(8),intent(in) :: grid_bohr(3,npts)
real(8),intent(in) :: Ptot(:,:)
real(8),intent(out) :: V_elec(npts)
end subroutine esp_at_grid_batch

module subroutine cosmo_fock_batch(npts, grid_bohr, nq, Q, nao, F)
implicit none
integer,intent(in) :: npts, nq, nao
real(8),intent(in) :: grid_bohr(3,npts), Q(npts,nq)
real(8),intent(inout) :: F(nao,nao,*)
end subroutine cosmo_fock_batch

module subroutine cosmo_force_elec_batch(npts, grid_bohr, qk, Ptot, ao_atom, natoms, F_shell, field)
implicit none
integer,intent(in) :: npts, natoms
real(8),intent(in) :: grid_bohr(3,npts), qk(npts)
real(8),intent(in) :: Ptot(:,:)
integer,intent(in) :: ao_atom(:)
real(8),intent(out) :: F_shell(3,natoms), field(3,npts)
end subroutine cosmo_force_elec_batch

module subroutine cosmo_hess_elec_batch(npts, grid_bohr, qk, Ptot, ao_atom, natoms, ncol, C, &
                                        gsh, hrow, Gd, W)
implicit none
integer,intent(in) :: npts, natoms, ncol
real(8),intent(in) :: grid_bohr(3,npts), qk(npts), Ptot(:,:), C(npts,3,ncol)
integer,intent(in) :: ao_atom(:)
real(8),intent(out) :: gsh(3,natoms,npts), hrow(3,3,natoms,npts), Gd(3,natoms,3,natoms)
real(8),intent(out) :: W(:,:,:)
end subroutine cosmo_hess_elec_batch

module subroutine esp_at_grid_batch_df(npts, grid_bohr, Ptot, V_elec, ok)
implicit none
integer,intent(in) :: npts
real(8),intent(in) :: grid_bohr(3,npts)
real(8),intent(in) :: Ptot(:,:)
real(8),intent(out) :: V_elec(npts)
logical,intent(out) :: ok
end subroutine esp_at_grid_batch_df

module subroutine cosmo_build_one_tess_matrix_shellderiv(tess_pos_bohr, dBk)
implicit none
real(8),intent(in) :: tess_pos_bohr(3)
real(8),intent(out) :: dBk(:,:,:)
end subroutine cosmo_build_one_tess_matrix_shellderiv

module integer function cgto_engine(ish, bas) result(n)
implicit none
integer,intent(in) :: ish
integer,intent(in) :: bas(*)
end function cgto_engine

module subroutine ovlp1e_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine ovlp1e_engine

module subroutine kin1e_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine kin1e_engine

module subroutine nuc1e_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine nuc1e_engine

module subroutine r1e_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine r1e_engine

module subroutine r1e_irp_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine r1e_irp_engine

module subroutine integrals_dipole_ao(nbf, R)
implicit none
integer,intent(in) :: nbf
real(8),intent(out) :: R(nbf,nbf,3)
end subroutine integrals_dipole_ao

module subroutine integrals_giao_1e(nbf, S1, H1)
implicit none
integer,intent(in) :: nbf
real(8),intent(out) :: S1(nbf,nbf,3), H1(nbf,nbf,3)
end subroutine integrals_giao_1e

module subroutine integrals_nmr_nucleus(nbf, rn, PSO, A11, A01)
implicit none
integer,intent(in) :: nbf
real(8),intent(in) :: rn(3)
real(8),intent(out) :: PSO(nbf,nbf,3), A11(nbf,nbf,9), A01(nbf,nbf,9)
end subroutine integrals_nmr_nucleus

module subroutine integrals_giao_jk(nbf, D, Jx, Kx, do_k, omega)
implicit none
integer,intent(in) :: nbf
real(8),intent(in) :: D(nbf,nbf)
real(8),intent(out) :: Jx(nbf,nbf,3), Kx(nbf,nbf,3)
logical,intent(in) :: do_k
real(8),intent(in) :: omega
end subroutine integrals_giao_jk

module subroutine integrals_giao_charges(nbf, n, pos, q, H1x)
implicit none
integer,intent(in) :: nbf, n
real(8),intent(in) :: pos(3,n), q(n)
real(8),intent(out) :: H1x(nbf,nbf,3)
end subroutine integrals_giao_charges

module subroutine integrals_giao_ri_j(nbf, D, Jx)
implicit none
integer,intent(in) :: nbf
real(8),intent(in) :: D(nbf,nbf)
real(8),intent(out) :: Jx(nbf,nbf,3)
end subroutine integrals_giao_ri_j

module subroutine integrals_giao_cosx_k(nbf, D, nat, coor_bohr, Kx, nx, dx, Kdx)
implicit none
integer,intent(in) :: nbf, nat, nx
real(8),intent(in) :: D(nbf,nbf), coor_bohr(3,nat), dx(nbf,nbf,nx)
real(8),intent(out) :: Kx(nbf,nbf,3), Kdx(nbf,nbf,nx)
end subroutine integrals_giao_cosx_k

module subroutine integrals_ao_atom(nbf, ao_atom)
implicit none
integer,intent(in) :: nbf
integer,intent(out) :: ao_atom(nbf)
end subroutine integrals_ao_atom

module subroutine integrals_k_general(nbf, nd, dm, K, omega)
implicit none
integer,intent(in) :: nbf, nd
real(8),intent(in) :: dm(nbf,nbf,nd)
real(8),intent(out) :: K(nbf,nbf,nd)
real(8),intent(in) :: omega
end subroutine integrals_k_general

module subroutine integrals_dipole_pulay(nbf, natoms, ao_atom, Ptot, dpul)
implicit none
integer,intent(in) :: nbf, natoms, ao_atom(nbf)
real(8),intent(in) :: Ptot(nbf,nbf)
real(8),intent(out) :: dpul(3,3,natoms)
end subroutine integrals_dipole_pulay

module subroutine ecp1e_engine(buf, dims, shls, atm, natm, bas, nbas, env, opt, cache)
implicit none
real(8) :: buf(*)
integer :: dims(2)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
integer(8),intent(in) :: cache
end subroutine ecp1e_engine

module subroutine ovlp1e_ip_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine ovlp1e_ip_engine

module subroutine kin1e_ip_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine kin1e_ip_engine

module subroutine nuc1e_ip_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine nuc1e_ip_engine

module subroutine grids1e_ip_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine grids1e_ip_engine

module subroutine grids1e_ip_engine_cached(buf, shls, atm, natm, bas, nbas, env, opt, cache)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
real(8) :: cache(*)
end subroutine grids1e_ip_engine_cached

module subroutine grids1e_ipip_engine_cached(buf, shls, atm, natm, bas, nbas, env, opt, cache)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
real(8) :: cache(*)
end subroutine grids1e_ipip_engine_cached

module subroutine grids1e_ipvip_engine_cached(buf, shls, atm, natm, bas, nbas, env, opt, cache)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
real(8) :: cache(*)
end subroutine grids1e_ipvip_engine_cached
module subroutine grids1e_vipj_engine_cached(buf, shls, atm, natm, bas, nbas, env, opt, cache)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
real(8) :: cache(*)
end subroutine grids1e_vipj_engine_cached
module subroutine grids1e_hess34_engine_cached(buf, shls, atm, natm, bas, nbas, env, opt, cache)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
real(8) :: cache(*)
end subroutine grids1e_hess34_engine_cached

module subroutine grids1e_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine grids1e_engine

module subroutine grids1e_engine_cached(buf, shls, atm, natm, bas, nbas, env, opt, cache)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
real(8) :: cache(*)
end subroutine grids1e_engine_cached

module subroutine rinv1e_ip_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine rinv1e_ip_engine

module subroutine twoe_ip1_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine twoe_ip1_engine

module subroutine twoe_ip123_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine twoe_ip123_engine

module subroutine twoe_ip123_grad_engine(acc, gam, shls, atm, natm, bas, nbas, env, opt, rc)
implicit none
real(8) :: acc(12)
real(8) :: gam(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
integer,intent(out) :: rc
end subroutine twoe_ip123_grad_engine

module subroutine ovlp1e_ipip_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine ovlp1e_ipip_engine

module subroutine ovlp1e_ipovlpip_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine ovlp1e_ipovlpip_engine

module subroutine kin1e_ipip_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine kin1e_ipip_engine

module subroutine kin1e_ipkinip_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine kin1e_ipkinip_engine

module subroutine nuc1e_ipip_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine nuc1e_ipip_engine

module subroutine nuc1e_ipnucip_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine nuc1e_ipnucip_engine

module subroutine twoe_ipip1_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine twoe_ipip1_engine

module subroutine twoe_ip1ip2_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine twoe_ip1ip2_engine

module subroutine twoe_ipvip1_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine twoe_ipvip1_engine

module subroutine twoe_ipip1_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine twoe_ipip1_optimizer_engine

module subroutine twoe_ipvip1_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine twoe_ipvip1_optimizer_engine

module subroutine twoe_ip1ip2_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine twoe_ip1ip2_optimizer_engine

module subroutine rinv1e_ipiprinv_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine rinv1e_ipiprinv_engine

module subroutine rinv1e_iprinvip_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine rinv1e_iprinvip_engine

module subroutine twoe_ip1_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine twoe_ip1_optimizer_engine

module subroutine twoe_ip123_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine twoe_ip123_optimizer_engine

module subroutine threec2e_ip1_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine threec2e_ip1_engine

module subroutine threec2e_ip2_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine threec2e_ip2_engine

module subroutine threec2e_ip1_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine threec2e_ip1_optimizer_engine

module subroutine threec2e_ip2_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine threec2e_ip2_optimizer_engine

module subroutine twoc2e_ip1_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine twoc2e_ip1_engine

module subroutine twoc2e_ip2_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine twoc2e_ip2_engine

module subroutine twoc2e_ip1_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine twoc2e_ip1_optimizer_engine

module subroutine twoc2e_ip2_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine twoc2e_ip2_optimizer_engine

module subroutine threec2e_ipip1_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine threec2e_ipip1_engine

module subroutine threec2e_ipvip1_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine threec2e_ipvip1_engine

module subroutine threec2e_ip1ip2_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine threec2e_ip1ip2_engine

module subroutine threec2e_ipip2_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine threec2e_ipip2_engine

module subroutine threec2e_ipip1_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine threec2e_ipip1_optimizer_engine

module subroutine threec2e_ipvip1_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine threec2e_ipvip1_optimizer_engine

module subroutine threec2e_ip1ip2_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine threec2e_ip1ip2_optimizer_engine

module subroutine threec2e_ipip2_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine threec2e_ipip2_optimizer_engine

module subroutine twoc2e_ipip1_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine twoc2e_ipip1_engine

module subroutine twoc2e_ip1ip2_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine twoc2e_ip1ip2_engine

module subroutine twoc2e_ipip1_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine twoc2e_ipip1_optimizer_engine

module subroutine twoc2e_ip1ip2_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine twoc2e_ip1ip2_optimizer_engine

module subroutine ecp1e_ipnuc_engine(buf, dims, shls, atm, natm, bas, nbas, env, opt, cache)
implicit none
real(8) :: buf(*)
integer :: dims(2)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
integer(8),intent(in) :: cache
end subroutine ecp1e_ipnuc_engine

module subroutine ecp1e_iprinv_engine(buf, dims, shls, atm, natm, bas, nbas, env, opt, cache)
implicit none
real(8) :: buf(*)
integer :: dims(2)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
integer(8),intent(in) :: cache
end subroutine ecp1e_iprinv_engine
module subroutine ecp1e_ipipnuc_engine(buf, dims, shls, atm, natm, bas, nbas, env, opt, cache)
implicit none
real(8) :: buf(*)
integer :: dims(2)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
integer(8),intent(in) :: cache
end subroutine ecp1e_ipipnuc_engine
module subroutine ecp1e_ipnucip_engine(buf, dims, shls, atm, natm, bas, nbas, env, opt, cache)
implicit none
real(8) :: buf(*)
integer :: dims(2)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
integer(8),intent(in) :: cache
end subroutine ecp1e_ipnucip_engine
module subroutine ecp1e_ipiprinv_engine(buf, dims, shls, atm, natm, bas, nbas, env, opt, cache)
implicit none
real(8) :: buf(*)
integer :: dims(2)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
integer(8),intent(in) :: cache
end subroutine ecp1e_ipiprinv_engine
module subroutine ecp1e_iprinvip_engine(buf, dims, shls, atm, natm, bas, nbas, env, opt, cache)
implicit none
real(8) :: buf(*)
integer :: dims(2)
integer :: shls(2)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
integer(8),intent(in) :: cache
end subroutine ecp1e_iprinvip_engine

module subroutine twoe_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine twoe_engine

module subroutine threec2e_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine threec2e_engine

module subroutine twoc2e_engine(buf, shls, atm, natm, bas, nbas, env, opt)
implicit none
real(8) :: buf(*)
integer :: shls(4)
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
integer(8),intent(in) :: opt
end subroutine twoc2e_engine

module subroutine twoe_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine twoe_optimizer_engine

module subroutine threec2e_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine threec2e_optimizer_engine

module subroutine twoc2e_optimizer_engine(opt, atm, natm, bas, nbas, env)
implicit none
integer(8),intent(out) :: opt
integer :: atm(*)
integer,intent(in) :: natm
integer :: bas(*)
integer,intent(in) :: nbas
real(8) :: env(*)
end subroutine twoc2e_optimizer_engine

end interface

end module mod_integrals
