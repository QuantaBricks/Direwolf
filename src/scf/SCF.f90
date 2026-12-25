! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! Main SCF iteration driver (Fock build, DIIS, convergence check) - SCFcycle.


subroutine SCFcycle(info,Emax,Pmax,itmax,iconv_out,econv_out,do_force,hi_reconverge)
use MOL_info
use mod_integrals, only: integrals_build_coulomb, integrals_set_accuracy, cosx_force_hi_grid, &
                         cosx_promote_md, near_singular_overlap, cosx_set_force_kscreen, &
                         incr_since_full, incr_full_period, cosx_all_hi, cosx_all_hi_force, engine_use_df_j, cosx_tail_full
use mod_exchange, only: HF_exchange_frac, exchange_build, cosx_enabled
use mod_density_fitting, only: df_build_coulomb
use mod_profile, only: prof_start, prof_stop
use mod_meminfo, only: mem_mark
use mod_output_format, only: set_buildmode, print_buildmode
use mod_scf_history, only: scf_hist_reset, scf_hist_record
use GRID_info, only: xcgrid_just_refined
use mod_xc, only: xc_uses_vv10
use mod_vv10, only: engine_vv10_nonself, vv10_just_activated, vv10_flush_on_switch
use mod_soscf, only: soscf_reset, soscf_step, newton_cg_step, newton_forget
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
INCLUDE 'parameter.h'
    real(8)    :: Emax,Pmax
    integer    :: itmax
    integer,intent(out) :: iconv_out
    real(8),intent(out) :: econv_out
    logical,intent(in) :: do_force
    logical,intent(in) :: hi_reconverge
    integer    :: iter,iconv
    integer    :: i,j,k,n,m,info,info_sol
    real(8)    :: E_n
    real(8)    :: Exc
    real(8)    :: Prms
    real(8),parameter :: COSX_MD_PRMS = 1.0d-4
    real(8),parameter :: COSX_HI_PRMS = 2.0d-5
    real(8),allocatable    :: Pa_n(:,:), Pb_n(:,:),Pc(:,:)
    real(8),allocatable    :: Pa_old(:,:), Pb_old(:,:)
    real(8) :: dft_dt
    real(8) :: Enl_postscf

    integer    :: DIIS_MAX,diis_n
    integer    :: damp_until
    integer    :: fdamp_until
    logical    :: fdamp_on, fdamp_hist
    real(8)    :: fdamp_old
    real(8),allocatable :: fd_Fa(:,:), fd_Fb(:,:)
    real(8)    :: damp_old
    logical    :: hi_frozen, hi_rebase, fz_phase, hi_stage_done
    logical    :: newton_announced, newton_verified, jfull_done, jfull_sp
    logical    :: newton_verify_on
    real(8),allocatable :: dFa_rj0(:,:), dFb_rj0(:,:)
    integer,parameter :: NEWTON_VERIFY_ITER = 20
    real(8)    :: Emax_eff, Pmax_eff, cosx_lo_pmax, e_noise_floor
    logical    :: hi_reconv
    logical,parameter :: COSX_ALL_HI_RUN = .false., COSX_HI_RECONVERGE = .false.
    logical,parameter :: COSX_HI_FLUSH = .false., COSX_HI_FROZEN = .false.
    real(8)    :: dE_fz, E_lo_conv
    real(8), allocatable :: dFa_fz(:,:), dFb_fz(:,:)
    real(8),allocatable :: dFa_hi(:,:),dFb_hi(:,:)
    logical    :: diis_active
    logical    :: diis_debug
    character(len=8) :: diis_dbg_env
    character(len=32) :: diis_env
    real(8),allocatable :: diis_Fa(:,:),diis_Fb(:,:)
    real(4),allocatable :: diis_Pa(:,:),diis_Pb(:,:)
    real(4),allocatable :: diis_ea(:,:),diis_eb(:,:)

    integer(8) :: wc1,wc2,wc6,wc_rate,wc_f0,wc_f1
    logical :: soscf_enable, soscf_active, newton_enable
    integer :: newton_start_iter
    logical :: newton_auto
    integer :: stab_mode, stab_rounds
    logical :: stab_pending, stab_took
    real(8) :: stab_lam
    character(len=16) :: stab_env
    real(8), allocatable :: prms_h(:)
    character(len=32) :: newton_iter_env
    character(len=32) :: newton_env, newton_start_env
    real(8) :: newton_grad_max
    character(len=8) :: soscf_env
    character(len=32) :: soscf_start_env
    real(8) :: soscf_grad_max
    iter = 1
    iconv = 0
    Prms = 0.0d0
    call system_clock(count_rate=wc_rate)
    call scf_hist_reset()

    soscf_env = ""
    call get_environment_variable("ENGINE_SOSCF", soscf_env)
    soscf_enable = (trim(soscf_env) .eq. "1")
    soscf_grad_max = 1.0d-2
    newton_env = ""
    call get_environment_variable("ENGINE_NEWTON", newton_env)
    newton_enable = (trim(newton_env) .eq. "1")
    call get_environment_variable("ENGINE_NEWTON_VERIFY", newton_env)
    newton_verify_on = (trim(newton_env) .eq. "1")
    call get_environment_variable("ENGINE_NEWTON", newton_env)
    newton_grad_max = 5.0d-3
    newton_start_iter = 64
    newton_auto = .false.
    stab_mode = 0; stab_rounds = 0; stab_pending = .false.
    call get_environment_variable("ENGINE_STABILITY", stab_env)
    if (len_trim(stab_env) .gt. 0) read(stab_env,*) stab_mode
    allocate(prms_h(0:max(itmax,1)+1)); prms_h = 0.0d0
    call get_environment_variable("ENGINE_NEWTON_ITER", newton_iter_env)
    if (len_trim(newton_iter_env) .gt. 0) read(newton_iter_env,*) newton_start_iter
    if (newton_enable) newton_start_iter = 3
    call get_environment_variable("ENGINE_NEWTON_START", newton_start_env)
    if (len_trim(newton_start_env) .gt. 0) read(newton_start_env,*) newton_grad_max
    call get_environment_variable("ENGINE_SOSCF_START", soscf_start_env)
    if (len_trim(soscf_start_env) .gt. 0) read(soscf_start_env,*) soscf_grad_max
    call soscf_reset()

    diis_dbg_env = ""
    damp_until = 0; damp_old = 0.5d0
    call get_environment_variable("ENGINE_DAMP_UNTIL", diis_dbg_env)
    if (len_trim(diis_dbg_env) .gt. 0) read(diis_dbg_env,*) damp_until
    call get_environment_variable("ENGINE_DAMP_OLD", diis_dbg_env)
    if (len_trim(diis_dbg_env) .gt. 0) read(diis_dbg_env,*) damp_old
    fdamp_until = 3; fdamp_old = 0.7d0; fdamp_on = .false.; fdamp_hist = .true.
    call get_environment_variable("ENGINE_FDAMP_HIST", diis_dbg_env)
    if (trim(diis_dbg_env) .eq. "0") fdamp_hist = .false.
    call get_environment_variable("ENGINE_FDAMP_UNTIL", diis_dbg_env)
    if (len_trim(diis_dbg_env) .gt. 0) read(diis_dbg_env,*) fdamp_until
    call get_environment_variable("ENGINE_FDAMP_OLD", diis_dbg_env)
    if (len_trim(diis_dbg_env) .gt. 0) read(diis_dbg_env,*) fdamp_old
        diis_debug = (engine_verbose .ge. 2)
    DIIS_MAX = 10
    do i = 1, Natoms
       associate (z => atoms(i)%charge)
       if ((z.ge.21 .and. z.le.30) .or. (z.ge.39 .and. z.le.48) .or. &
           (z.ge.57 .and. z.le.80) .or. (z.ge.89 .and. z.le.112)) DIIS_MAX = 15
       end associate
    enddo
    call get_environment_variable("ENGINE_DIIS_WINDOW", diis_env)
    if (len_trim(diis_env) .gt. 0) read(diis_env,*) DIIS_MAX
    if (DIIS_MAX .lt. 1) DIIS_MAX = 1
    if (.not. engine_quiet) print *,"DIIS window size:",DIIS_MAX
    diis_n = 0
    hi_rebase = .false.
    fz_phase = .false.
    newton_announced = .false.
    newton_verified = .false.
    call newton_forget(.true.)
    jfull_done = .false.
    hi_stage_done = .false.
    dE_fz = 0
    cosx_lo_pmax = 1.0d-5
    cosx_all_hi = cosx_enabled .and. COSX_ALL_HI_RUN
    block
       character(len=8) :: eh
       integer :: ehs
       call get_environment_variable("ENGINE_COSX_ALLHI", eh, status=ehs)
       if (ehs .eq. 0 .and. trim(eh) .eq. "1") cosx_all_hi = cosx_enabled
       call get_environment_variable("ENGINE_COSX_COMP", eh, status=ehs)
       if (cosx_enabled .and. ehs .eq. 0 .and. trim(eh) .eq. "2") hi_stage_done = .true.
    end block
    if (cosx_all_hi) then
       cosx_force_hi_grid = .true.
       hi_stage_done = .true.
       cosx_all_hi_force = do_force
       if (do_force) call cosx_set_force_kscreen(.true.)
    endif
    hi_reconv = COSX_HI_RECONVERGE .or. hi_reconverge
    hi_frozen = COSX_HI_FROZEN
    allocate(diis_Fa(nconts*(nconts+1)/2,DIIS_MAX))
    allocate(diis_ea(nconts*(nconts+1)/2,DIIS_MAX))
    allocate(diis_Pa(nconts*(nconts+1)/2,DIIS_MAX))
    allocate(diis_Fb(nconts*(nconts+1)/2,DIIS_MAX))
    allocate(diis_eb(nconts*(nconts+1)/2,DIIS_MAX))
    allocate(diis_Pb(nconts*(nconts+1)/2,DIIS_MAX))

    if (.not. engine_quiet) &
       print *,"cycle     Density_change     E_change(Hartree)  Total Energy(Hartree)   Exc(Hartree)  Diag.(s)  DFT(s)  Total(s)"
       call engine_startup_mark("SCF header")
    do while (iter .le. itmax)
        call system_clock(wc1)
        diis_active = .false.
        if (xcgrid_just_refined .or. (vv10_just_activated .and. vv10_flush_on_switch)) then
           diis_n = 0
           call newton_forget(.false.)
           if (diis_debug) print *,"RTDBG DIIS history flushed after XC grid promotion / VV10 activation"
        endif
        xcgrid_just_refined = .false.
        vv10_just_activated = .false.
        soscf_active = .false.
        if (stab_pending) then
           soscf_active = .true.
           stab_pending = .false.
           diis_n = 0
        endif
        if (.not. soscf_active .and. newton_start_iter .gt. 0 .and. iter .ge. newton_start_iter) then
           call prof_start("diag")
           call newton_cg_step(C_a, C_b, eLev_a, eLev_b, n_alpha, n_beta, Prms, newton_grad_max, 0.3d0, 12, soscf_active, &
                               e_now=E)
           call prof_stop("diag")
           if (soscf_active) then
              diis_n = 0
              if (.not. engine_quiet .and. .not. newton_announced) then
                 print "(2X,A,I3,A)", "Newton-CG orbital optimization from cycle ", iter, " (second-order SCF)"
                 newton_announced = .true.
              endif
           endif
        endif
        if (soscf_enable .and. iter .gt. 2 .and. .not. soscf_active) then
           call prof_start("diag")
           call soscf_step(nconts, n_alpha, Fa, S, C_a, eLev_a, soscf_grad_max, soscf_active, 1)
           if (soscf_active .and. Multi .ne. 1) then
              call soscf_step(nconts, n_beta, Fb, S, C_b, eLev_b, 1.0d30, soscf_active, 2)
           endif
           call prof_stop("diag")
           if (soscf_active) then
              if (Multi .eq. 1) then
                 C_b = C_a
                 eLev_b = eLev_a
              endif
              if (diis_n .ne. 0) then
                 if (.not. engine_quiet) print *, &
                    "ENGINE_SOSCF: orbital gradient small enough, switching from DIIS to SOSCF orbital rotation"
                 diis_n = 0
              endif
           endif
        endif
        if (.not. soscf_active) then
           fdamp_on = (fdamp_until .gt. 0 .and. iter .le. fdamp_until .and. .not. fz_phase)
           if (fdamp_on .and. iter .gt. 1 .and. fdamp_hist) then
              block
                 real(8),allocatable :: Fa_raw(:,:), Fb_raw(:,:)
                 allocate(Fa_raw(nconts,nconts), Fb_raw(nconts,nconts))
                 Fa_raw = Fa; if (multi .ne. 1) Fb_raw = Fb
                 call diis_extrapolate(nconts, multi, iter, Fa, Fb, Pa, Pb, S, X, &
                                       DIIS_MAX, diis_n, diis_Fa, diis_Fb, diis_Pa, diis_Pb, &
                                       diis_ea, diis_eb, diis_debug, diis_active)
                 Fa = Fa_raw; if (multi .ne. 1) Fb = Fb_raw
                 diis_active = .false.
              end block
           endif
           if (fdamp_on) then
              if (iter .eq. 1 .or. .not. allocated(fd_Fa)) then
                 if (allocated(fd_Fa)) deallocate(fd_Fa, fd_Fb)
                 allocate(fd_Fa(nconts,nconts), fd_Fb(nconts,nconts))
                 fd_Fa = Fa; fd_Fb = Fa
                 if (multi .ne. 1) fd_Fb = Fb
              else
                 Fa = (1.0d0-fdamp_old)*Fa + fdamp_old*fd_Fa
                 fd_Fa = Fa
                 if (multi .ne. 1) then
                    Fb = (1.0d0-fdamp_old)*Fb + fdamp_old*fd_Fb
                    fd_Fb = Fb
                 endif
              endif
           endif
           if (iter .gt. 1 .and. .not. fdamp_on) then
              call prof_start("diis_extrapolate")
              call diis_extrapolate(nconts, multi, iter, Fa, Fb, Pa, Pb, S, X, &
                                     DIIS_MAX, diis_n, diis_Fa, diis_Fb, diis_Pa, diis_Pb, &
                                     diis_ea, diis_eb, diis_debug, diis_active)
              call prof_stop("diis_extrapolate")
              call mem_mark("SCF cycle after the DIIS extrapolation", engine_verbose)
           endif
           call prof_start("diag")
           call solHFR_KS(info_sol, Prms, near_singular_overlap)
           call prof_stop("diag")
           call mem_mark("SCF cycle after the diagonalisation", engine_verbose)
        endif
        call system_clock(wc2)

        call prof_start("density_build")
        allocate(Pa_n(nconts,nconts))
        if (multi .eq. 1) then
           allocate(Pb_n(0,0))
        else
           allocate(Pb_n(nconts,nconts))
        endif
        call density_from_orbitals(C_a, n_alpha, Pa_n)
        if (multi .ne. 1) call density_from_orbitals(C_b, n_beta, Pb_n)
        call prof_stop("density_build")
    if (.not. soscf_active .and. .not. fdamp_on .and. iter .gt. 1 .and. (.not. diis_active .or. iter .le. damp_until)) then
       Pa_n = Pa_n*(1.0d0-damp_old) + Pa*damp_old
       if (multi .ne. 1) Pb_n = Pb_n*(1.0d0-damp_old) + Pb*damp_old
    endif
    allocate(Pa_old(nconts,nconts))
    if (multi .eq. 1) then
       allocate(Pb_old(0,0))
    else
       allocate(Pb_old(nconts,nconts))
    endif
    Pa_old = Pa
    if (multi .ne. 1) Pb_old = Pb
    Pa = Pa_n
    if (multi .eq. 1) then
       Pb = Pa_n
    else
       Pb = Pb_n
    endif
    Fa = 0
    Fb = 0
        if (engine_use_df_j .and. iter .gt. 1 .and. Prms .gt. 0.0d0 .and. Prms .lt. 1.0d2*Pmax) then
           block
              logical :: tail_sp
              tail_sp = .false.
              if (.not. tail_sp) incr_since_full = incr_full_period
           end block
        endif
        block
           logical, save :: tail_was = .false., tail_on = .false., tail_env_read = .false.
           character(len=16) :: tail_env
           integer :: tail_stat
           if (.not. tail_env_read) then
              call get_environment_variable("ENGINE_COSX_TAIL_FULL", tail_env, status=tail_stat)
              if (tail_stat .eq. 0) tail_on = (trim(tail_env) .eq. '1')
              tail_env_read = .true.
           endif
           if (iter .le. 1) tail_was = .false.
           cosx_tail_full = tail_on .and. cosx_enabled .and. (iter .gt. 1 .and. Prms .gt. 0.0d0 .and. Prms .lt. 1.0d4*Pmax)
           if (cosx_tail_full .and. .not. tail_was) then
              diis_n = 0
              call newton_forget(.false.)
           endif
           tail_was = cosx_tail_full
        end block
        call system_clock(wc_f0)
        if (multi .eq. 1) then
           call scf_build_fock(Pa_n, Pa_n, diis_debug, iter, Prms, Exc, E_n, dft_dt, do_force)
        else
           call scf_build_fock(Pa_n, Pb_n, diis_debug, iter, Prms, Exc, E_n, dft_dt, do_force)
        endif
        call mem_mark("SCF cycle after the Fock build", engine_verbose)
        call system_clock(wc_f1)
        if (fz_phase) then
           Fa = Fa + dFa_fz
           if (multi .ne. 1) Fb = Fb + dFb_fz
           E_n = E_n + dE_fz
        endif
        if (iter .eq. 1) then
           block
           use mod_integrals, only: engine_use_df_j, engine_use_df_k, direct_mode, df_direct_mode
           use GRID_info, only: grid_cache_mode
           character(len=32) :: j_mode, k_mode, vxc_mode
           if (engine_use_df_j) then
              j_mode = "DF, "//trim(merge("DIRECT","STORE ",df_direct_mode))
           else
              j_mode = "exact, "//trim(merge("DIRECT","STORE ",direct_mode))
           endif
           if (cosx_enabled) then
              k_mode = "COSX (grid, always recomputed)"
           else if (HF_exchange_frac .le. 0.0d0) then
              k_mode = "N/A (no exact exchange)"
           else if (engine_use_df_k) then
              k_mode = "DF, "//trim(merge("DIRECT","STORE ",df_direct_mode))
           else
              k_mode = "exact, "//trim(merge("DIRECT","STORE ",direct_mode))
           endif
           vxc_mode = trim(merge("STORE (grid cached)      ","DIRECT (recomputed/batch)",grid_cache_mode))
           if (.not. engine_quiet) call set_buildmode(j_mode, k_mode, vxc_mode)
           end block
        endif
        allocate(Pc(nconts,nconts))
        if (multi .eq. 1) then
           Pc = (Pa_n+Pa_n)-(Pa_old+Pa_old)
        else
           Pc = (Pa_n+Pb_n)-(Pa_old+Pb_old)
        endif
        deallocate(Pa_old,Pb_old)

        Prms = 0
        do i = 1,nconts
           do j = i,nconts
              Prms = Pc(i,j)**2 + Prms
           enddo
        enddo

        Prms = (Prms/((nconts+1)*nconts/2))**0.5
        if (near_singular_overlap) then
           block
              real(8),allocatable :: Tm(:,:)
              real(8) :: tr
              integer :: ii, jj
              allocate(Tm(nconts,nconts))
              call dgemm('N','N',nconts,nconts,nconts,1.0d0,Pc,nconts,S,nconts,0.0d0,Tm,nconts)
              tr = 0.0d0
              do jj = 1,nconts
                 do ii = 1,nconts
                    tr = tr + Tm(ii,jj)*Tm(jj,ii)
                 enddo
              enddo
              Prms = min(Prms, sqrt(max(tr,0.0d0))/dble(nconts))
              deallocate(Tm)
           end block
        endif
        if (iter .le. itmax) prms_h(iter) = Prms
        call system_clock(wc6)
        if (.not. engine_quiet .and. engine_verbose .ge. 1) then
           print '(A,F9.3,A,F9.3,A,F9.3,A)', " SCF cycle split: before the Fock build ", &
                 real(wc_f0-wc1,8)/wc_rate, " s, Fock build ", &
                 real(wc_f1-wc_f0,8)/wc_rate, " s, after ", &
                 real(wc6-wc_f1,8)/wc_rate, " s"
        endif
        if (.not. ieee_is_finite(E_n + E_rep) .or. .not. ieee_is_finite(Prms)) then
           write(*,'(/,A,I0,A)') ' ERROR [SCF]: the total energy is not finite at cycle ', iter, '.'
           write(*,'(A,ES12.4,A,ES12.4,A,ES12.4)') '   E_n+E_rep = ', E_n+E_rep, '   Exc = ', Exc, '   density change = ', Prms
           write(*,'(A)') '   A non-finite Coulomb (J), exchange (K) or XC matrix was built.'
           call flush(6)
           error stop 'SCF: non-finite total energy'
        endif
        if (.not. engine_quiet) then
           write(*,"(I4,F16.9,4X,F20.9,4X,F16.9,F16.9,2X,F8.3,F8.3,F8.3)")  &
                  iter,Prms,(E_n+E_rep)-E,E_n+E_rep,Exc, &
                  real(wc2-wc1,8)/wc_rate, dft_dt, real(wc6-wc1,8)/wc_rate
           call flush(6)
        elseif (engine_verbose >= 2) then
           write(*,"(2X,'[scf] iter ',I3,'  E = ',F18.9,'  dE = ',ES10.3,'  dP = ',ES10.3,'  t = ',F7.1,' s')") &
                  iter, E_n+E_rep, (E_n+E_rep)-E, Prms, real(wc6-wc1,8)/wc_rate
           call flush(6)
        endif
        call scf_hist_record(iter, Prms, (E_n+E_rep)-E, E_n+E_rep, Exc, &
                              real(wc2-wc1,8)/wc_rate, dft_dt, real(wc6-wc1,8)/wc_rate)

        deallocate(Pc)
        econv_out = abs(E_n+E_rep-E)
        if (soscf_active .and. (E_n+E_rep-E) .gt. 1.0d-6) call soscf_reset()
        Emax_eff = Emax
        Pmax_eff = Pmax
        if (cosx_enabled .and. (do_force .or. hi_reconverge) .and. hi_reconv .and. .not. hi_stage_done .and. &
            .not. cosx_force_hi_grid .and. .not. fz_phase .and. cosx_lo_pmax .gt. 0.0d0) then
           Pmax_eff = max(Pmax, cosx_lo_pmax)
           Emax_eff = max(Emax, 1.0d-2*cosx_lo_pmax)
        endif
        e_noise_floor = 0.0d0
        Emax_eff = max(Emax_eff, e_noise_floor)
        if (econv_out.le.Emax_eff .and. Prms.le.Pmax_eff) then
            if (newton_verify_on .and. .not. newton_verified .and. .not. soscf_active .and. newton_start_iter .ne. 0 &
                .and. iter .ge. NEWTON_VERIFY_ITER &
                .and. .not. fz_phase .and. .not. cosx_force_hi_grid) then
               newton_verified = .true.
               newton_start_iter = iter + 1
               if (.not. engine_quiet) print '(2X,A,I3,A)', 'Convergence reached at cycle ', iter, &
                  ' after many DIIS cycles: checking it with a Newton-CG step'
               E = E_n+E_rep
               Pa = Pa_n
               if (multi .eq. 1) then
                  Pb = Pa_n
               else
                  Pb = Pb_n
               endif
               deallocate(Pa_n)
               deallocate(Pb_n)
               iter = iter + 1
               cycle
            endif
             if (.not. engine_quiet) &
                print '("Convergence: dE=",ES10.3," Hartree, dP=",ES10.3)',E_n+E_rep-E,Prms
            jfull_sp = .false.
            if (.not. jfull_done .and. .not. jfull_sp .and. incr_since_full .gt. 0 .and. engine_use_df_j) then
               jfull_done = .true.
               allocate(dFa_rj0(nconts,nconts), dFb_rj0(nconts,nconts))
               dFa_rj0 = -Fa
               dFb_rj0 = -Fb
               incr_since_full = incr_full_period
               if (multi .eq. 1) then
                  call scf_build_fock(Pa_n, Pa_n, diis_debug, iter, Prms, Exc, E_n, dft_dt, do_force)
               else
                  call scf_build_fock(Pa_n, Pb_n, diis_debug, iter, Prms, Exc, E_n, dft_dt, do_force)
               endif
               dFa_rj0 = dFa_rj0 + Fa
               dFb_rj0 = dFb_rj0 + Fb
               call newton_forget(.false.)
               call diis_shift_history(nconts, multi, dFa_rj0, dFb_rj0, S, X, diis_n, DIIS_MAX, &
                                       diis_Fa, diis_Fb, diis_Pa, diis_Pb, diis_ea, diis_eb)
               deallocate(dFa_rj0, dFb_rj0)
               E = E_n+E_rep
               Pa = Pa_n
               if (multi .eq. 1) then
                  Pb = Pa_n
               else
                  Pb = Pb_n
               endif
               deallocate(Pa_n)
               deallocate(Pb_n)
               iter = iter + 1
               cycle
            endif
            if (cosx_enabled .and. fz_phase) then
               fz_phase = .false.
               hi_stage_done = .true.
               cosx_force_hi_grid = .true.
               call newton_forget(.false.)
               call cosx_set_force_kscreen(.true.)
               allocate(dFa_hi(nconts,nconts),dFb_hi(nconts,nconts))
               dFa_hi = -Fa
               dFb_hi = -Fb
               incr_since_full = incr_full_period
               if (multi .eq. 1) then
                  call scf_build_fock(Pa_n, Pa_n, diis_debug, iter, Prms, Exc, E_n, dft_dt, do_force)
               else
                  call scf_build_fock(Pa_n, Pb_n, diis_debug, iter, Prms, Exc, E_n, dft_dt, do_force)
               endif
               dFa_hi = dFa_hi + Fa
               dFb_hi = dFb_hi + Fb
               call newton_forget(.false.)
               call diis_shift_history(nconts, multi, dFa_hi, dFb_hi, S, X, diis_n, DIIS_MAX, &
                                       diis_Fa, diis_Fb, diis_Pa, diis_Pb, diis_ea, diis_eb)
               deallocate(dFa_hi,dFb_hi,dFa_fz,dFb_fz)
               E = E_n+E_rep
               Pa = Pa_n
               if (multi .eq. 1) then
                  Pb = Pa_n
               else
                  Pb = Pb_n
               endif
               deallocate(Pa_n)
               deallocate(Pb_n)
               iter = iter + 1
               cycle
            endif
            if (cosx_enabled .and. .not. hi_stage_done .and. .not. cosx_force_hi_grid) then
               cosx_force_hi_grid = .true.
               call newton_forget(.false.)
               if (engine_verbose .ge. 2) print '(A,L2)', ' COSX hi grid: SCF re-converged on it for the gradient:', &
                  (do_force .or. hi_reconverge) .and. hi_reconv
               if (do_force) call cosx_set_force_kscreen(.true.)
               hi_rebase = (do_force .or. hi_reconverge) .and. hi_reconv .and. diis_n .gt. 0 .and. .not. COSX_HI_FLUSH
               if (hi_rebase) then
                  allocate(dFa_hi(nconts,nconts),dFb_hi(nconts,nconts))
                  dFa_hi = -Fa
                  dFb_hi = -Fb
               endif
               E_lo_conv = E_n
               if (multi .eq. 1) then
                  call scf_build_fock(Pa_n, Pa_n, diis_debug, iter, Prms, Exc, E_n, dft_dt, do_force)
               else
                  call scf_build_fock(Pa_n, Pb_n, diis_debug, iter, Prms, Exc, E_n, dft_dt, do_force)
               endif
               if (hi_rebase) then
                  dFa_hi = dFa_hi + Fa
                  dFb_hi = dFb_hi + Fb
               endif
               if (.not. hi_reconv) goto 7711
               if (do_force .or. hi_reconverge) then
                  if (hi_rebase) then
                     call newton_forget(.false.)
                     call diis_shift_history(nconts, multi, dFa_hi, dFb_hi, S, X, diis_n, DIIS_MAX, &
                                             diis_Fa, diis_Fb, diis_Pa, diis_Pb, diis_ea, diis_eb)
                     if (hi_frozen) then
                        allocate(dFa_fz(nconts,nconts),dFb_fz(nconts,nconts))
                        dFa_fz = dFa_hi
                        dFb_fz = dFb_hi
                        dE_fz = E_n - E_lo_conv
                        fz_phase = .true.
                        cosx_force_hi_grid = .false.
                        call cosx_set_force_kscreen(.false.)
                     endif
                     deallocate(dFa_hi,dFb_hi)
                  else
                     diis_n = 0
                  endif
                  E = E_n+E_rep
                  Pa = Pa_n
                  if (multi .eq. 1) then
                     Pb = Pa_n
                  else
                     Pb = Pb_n
                  endif
                  deallocate(Pa_n)
                  deallocate(Pb_n)
                  iter = iter + 1
                  cycle
               endif
            endif
7711        continue
            if (stab_mode .gt. 0 .and. stab_rounds .lt. 3) then
               stab_rounds = stab_rounds + 1
               Pa = Pa_n
               if (multi .eq. 1) then
                  Pb = Pa_n
               else
                  Pb = Pb_n
               endif
               call newton_cg_step(C_a, C_b, eLev_a, eLev_b, n_alpha, n_beta, Prms, 1.0d30, 0.5d0, 12, &
                                   stab_took, stab_mode, stab_lam)
               if (stab_took) then
                  print *, "STABILITY: rotated orbitals along the unstable mode, re-converging SCF"
                  stab_pending = .true.
                  diis_n = 0
                  E = E_n+E_rep
                  deallocate(Pa_n)
                  deallocate(Pb_n)
                  iter = iter + 1
                  cycle
               endif
            endif
            iconv = 1
            if (soscf_active .or. newton_announced) then
               block
                  character(len=8) :: ecan
                  call get_environment_variable("ENGINE_NO_CANON", ecan)
                  if (trim(ecan) .ne. "1") then
                     call canonicalize_spin(nconts, n_alpha, Fa, C_a, eLev_a)
                     if (multi .eq. 1) then
                        C_b = C_a ; eLev_b = eLev_a
                     else
                        call canonicalize_spin(nconts, n_beta, Fb, C_b, eLev_b)
                     endif
                  endif
               end block
            endif
            E = E_n+E_rep
            Pa = Pa_n
            if (multi .eq. 1) then
               Pb = Pa_n
            else
               Pb = Pb_n
            endif
            deallocate(Pa_n)
            deallocate(Pb_n)
            if (xc_uses_vv10() .and. engine_vv10_nonself) then
               call DFT_vv10_postscf_aca(Enl_postscf)
               E = E + Enl_postscf
            endif
            exit
        endif

        E = E_n+E_rep
        Pa = Pa_n
        if (multi .eq. 1) then
           Pb = Pa_n
        else
           Pb = Pb_n
        endif
        deallocate(Pa_n)
        deallocate(Pb_n)
        iter = iter +1
    enddo

    deallocate(diis_Fa,diis_ea,diis_Pa)
    deallocate(diis_Fb,diis_eb,diis_Pb)

    if (iconv .eq. 0) then
       print *,"SCF FAILED"
    else if (.not. engine_quiet) then
       print *,"SCF converged"
    endif
    if (.not. engine_quiet) then
       print *, '[SCFEND]'
       print *
       call print_buildmode()
    endif

    iconv_out = iconv

end subroutine

subroutine canonicalize_spin(nconts, nocc, F, C, e)
implicit none
integer,intent(in) :: nconts, nocc
real(8),intent(in) :: F(nconts,nconts)
real(8),intent(inout) :: C(nconts,nconts), e(nconts)
real(8),allocatable :: FC(:,:), Fb(:,:), Cn(:,:), w(:), work(:)
integer :: nv, info, lwork, blk, i0, nb
real(8) :: wq(1)
external :: dgemm, dsyev
allocate(FC(nconts,nconts), Cn(nconts,nconts))
do blk = 1,2
   if (blk .eq. 1) then
      i0 = 1 ; nb = nocc
   else
      i0 = nocc + 1 ; nb = nconts - nocc
   endif
   if (nb .le. 0) cycle
   allocate(Fb(nb,nb), w(nb))
   call dgemm('N','N',nconts,nb,nconts,1.0d0,F,nconts,C(1,i0),nconts,0.0d0,FC,nconts)
   call dgemm('T','N',nb,nb,nconts,1.0d0,C(1,i0),nconts,FC,nconts,0.0d0,Fb,nb)
   Fb = 0.5d0*(Fb + transpose(Fb))
   call dsyev('V','U',nb,Fb,nb,w,wq,-1,info)
   lwork = int(wq(1)) ; allocate(work(lwork))
   call dsyev('V','U',nb,Fb,nb,w,work,lwork,info)
   deallocate(work)
   if (info .eq. 0) then
      call dgemm('N','N',nconts,nb,nb,1.0d0,C(1,i0),nconts,Fb,nb,0.0d0,Cn,nconts)
      C(:,i0:i0+nb-1) = Cn(:,1:nb)
      e(i0:i0+nb-1) = w
   endif
   deallocate(Fb, w)
enddo
deallocate(FC, Cn)
end subroutine canonicalize_spin

subroutine density_from_orbitals(C, nocc, P)
use MOL_info, only: nconts
use omp_lib, only: omp_get_max_threads
implicit none
interface
   subroutine openblas_set_num_threads(num_threads) bind(c, name="openblas_set_num_threads")
   use iso_c_binding, only: c_int
   integer(c_int),value :: num_threads
   end subroutine openblas_set_num_threads
end interface
real(8),intent(in) :: C(nconts,nconts)
integer,intent(in) :: nocc
real(8),intent(out) :: P(nconts,nconts)
integer :: i, j
P = 0.0d0
if (nocc .le. 0) return
call openblas_set_num_threads(omp_get_max_threads())
call dsyrk('U', 'N', nconts, nocc, 1.0d0, C, nconts, 0.0d0, P, nconts)
call openblas_set_num_threads(1)
!$omp parallel do private(i, j) schedule(static)
do j = 1,nconts
   do i = j+1,nconts
      P(i,j) = P(j,i)
   enddo
enddo
!$omp end parallel do
end subroutine density_from_orbitals
