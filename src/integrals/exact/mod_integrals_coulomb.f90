! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! Exact (non-fitted) 4-center Coulomb matrix build via direct ERI quartets.

submodule (mod_integrals) coulomb_impl
implicit none
contains

module subroutine integrals_build_coulomb(nConts, Ptot, J)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Ptot(nConts,nConts)
    real(8),intent(out) :: J(nConts,nConts)
    real(8),allocatable :: dP(:,:), dJ(:,:)
    character(len=8) :: envval
    logical :: do_full
    integer :: ios

    if (.not. incr_fock_env_checked) then
       envval = ""
       call get_environment_variable("ENGINE_INCREMENTAL_FOCK", envval)
       if (trim(envval) .eq. "1") incr_fock_enabled = .true.
       if (trim(envval) .eq. "0") incr_fock_enabled = .false.
       envval = ""
       call get_environment_variable("ENGINE_INCR_FULL_PERIOD", envval)
       if (len_trim(envval) .gt. 0) read(envval,*,iostat=ios) incr_full_period
       incr_fock_env_checked = .true.
    endif

    do_full = (.not. incr_fock_enabled) .or. (.not. incr_has_prev) &
              .or. (incr_since_full .ge. incr_full_period)

    if (do_full) then
       if (direct_mode) then
          call build_coulomb_direct_1(nConts, Ptot, J)
       else
          call build_coulomb_store(nConts, Ptot, J)
       endif
       incr_since_full = 0
    else
       allocate(dP(nConts,nConts), dJ(nConts,nConts))
       dP = Ptot - incr_Ptot_prev
       if (direct_mode) then
          call build_coulomb_direct_1(nConts, dP, dJ, is_incremental=.true.)
       else
          call build_coulomb_store(nConts, dP, dJ)
       endif
       J = incr_J_prev + dJ
       deallocate(dP, dJ)
       incr_since_full = incr_since_full + 1
    endif

    if (incr_fock_enabled) then
       if (.not. allocated(incr_Ptot_prev)) then
          allocate(incr_Ptot_prev(nConts,nConts), incr_J_prev(nConts,nConts))
       endif
       incr_Ptot_prev = Ptot
       incr_J_prev = J
       incr_has_prev = .true.
    endif
end subroutine integrals_build_coulomb

module logical function is_canonical_quartet(e1,e2,e3,e4) result(ok)
    implicit none
    integer,intent(in) :: e1,e2,e3,e4
    integer :: pq,rs
    if (e1 < e2 .or. e3 < e4) then
       ok = .false.
       return
    endif
    pq = e1*(e1+1)/2 + e2
    rs = e3*(e3+1)/2 + e4
    ok = (pq >= rs)
end function is_canonical_quartet

module subroutine accumulate_quartet_J(e1,e2,e3,e4,val,nConts,Ptot,J)
    implicit none
    integer,intent(in) :: e1,e2,e3,e4,nConts
    real(8),intent(in) :: val
    real(8),intent(in) :: Ptot(nConts,nConts)
    real(8),intent(inout) :: J(nConts,nConts)
    logical :: s12,s34,sbk
    integer :: a1,a2,a3,a4

    a1 = e1+1; a2 = e2+1; a3 = e3+1; a4 = e4+1
    s12 = (e1 .eq. e2)
    s34 = (e3 .eq. e4)
    sbk = (e1 .eq. e3) .and. (e2 .eq. e4)

    J(a1,a2) = J(a1,a2) + val*Ptot(a3,a4)
    if (.not. s12) J(a2,a1) = J(a2,a1) + val*Ptot(a3,a4)
    if (.not. s34) J(a1,a2) = J(a1,a2) + val*Ptot(a4,a3)
    if ((.not. s12) .and. (.not. s34)) J(a2,a1) = J(a2,a1) + val*Ptot(a4,a3)
    if (.not. sbk) then
       J(a3,a4) = J(a3,a4) + val*Ptot(a1,a2)
       if (.not. s34) J(a4,a3) = J(a4,a3) + val*Ptot(a1,a2)
       if (.not. s12) J(a3,a4) = J(a3,a4) + val*Ptot(a2,a1)
       if ((.not. s12) .and. (.not. s34)) J(a4,a3) = J(a4,a3) + val*Ptot(a2,a1)
    endif
end subroutine accumulate_quartet_J

module subroutine expand_quartet_tuples(e1,e2,e3,e4,n_out,idx_out)
    implicit none
    integer,intent(in) :: e1,e2,e3,e4
    integer,intent(out) :: n_out
    integer,intent(out) :: idx_out(4,8)
    integer :: perm(4,8)
    logical :: seen(8)
    integer :: p,q

    perm(:,1) = (/ e1,e2,e3,e4 /)
    perm(:,2) = (/ e2,e1,e3,e4 /)
    perm(:,3) = (/ e1,e2,e4,e3 /)
    perm(:,4) = (/ e2,e1,e4,e3 /)
    perm(:,5) = (/ e3,e4,e1,e2 /)
    perm(:,6) = (/ e4,e3,e1,e2 /)
    perm(:,7) = (/ e3,e4,e2,e1 /)
    perm(:,8) = (/ e4,e3,e2,e1 /)

    seen = .false.
    n_out = 0
    do p = 1,8
       if (seen(p)) cycle
       do q = p+1,8
          if (.not.seen(q)) then
             if (all(perm(:,q) == perm(:,p))) seen(q) = .true.
          endif
       enddo
       n_out = n_out+1
       idx_out(:,n_out) = perm(:,p)
    enddo
end subroutine expand_quartet_tuples

module subroutine build_coulomb_pk_list(nConts)
    implicit none
    integer,intent(in) :: nConts
    integer :: p,q,r,s,pq,rs
    real(8) :: val
    integer(8) :: dbg_total, dbg_skipped, c, tot_row, skip_row
    integer(8),allocatable :: cnt(:), off(:)

    coulomb_npairs = nConts*(nConts+1)/2
    dbg_total = 0
    dbg_skipped = 0

    allocate(cPK_pp(coulomb_npairs),cPK_qq(coulomb_npairs))
    do p = 1,nConts
       do q = 1,p
          cPK_pp(p*(p-1)/2+q) = p
          cPK_qq(p*(p-1)/2+q) = q
       enddo
    enddo

    allocate(cnt(nConts),off(nConts))
    !$omp parallel do schedule(dynamic,1) default(shared) &
    !$omp   private(p,q,r,s,pq,rs,c,tot_row,skip_row) reduction(+:dbg_total,dbg_skipped)
    do p = 1,nConts
       c = 0; tot_row = 0; skip_row = 0
       do q = 1,p
          pq = p*(p-1)/2 + q
          do r = 1,p
             do s = 1,r
                rs = r*(r-1)/2 + s
                if (rs > pq) cycle
                tot_row = tot_row + 1
                if (schwarz_bound(ao_shell(p),ao_shell(q))*schwarz_bound(ao_shell(r),ao_shell(s)) &
                    .lt. SCHWARZ_CUTOFF) then
                   skip_row = skip_row + 1
                   cycle
                endif
                c = c + 1
             enddo
          enddo
       enddo
       cnt(p) = c
       dbg_total = dbg_total + tot_row
       dbg_skipped = dbg_skipped + skip_row
    enddo
    !$omp end parallel do

    off(1) = 0
    do p = 2,nConts
       off(p) = off(p-1) + cnt(p-1)
    enddo
    cPK_n = off(nConts) + cnt(nConts)

    allocate(cPK_pq(cPK_n),cPK_rs(cPK_n),cPK_val(cPK_n))

    !$omp parallel do schedule(dynamic,1) default(shared) private(p,q,r,s,pq,rs,c,val)
    do p = 1,nConts
       c = off(p)
       do q = 1,p
          pq = p*(p-1)/2 + q
          do r = 1,p
             do s = 1,r
                rs = r*(r-1)/2 + s
                if (rs > pq) cycle
                if (schwarz_bound(ao_shell(p),ao_shell(q))*schwarz_bound(ao_shell(r),ao_shell(s)) &
                    .lt. SCHWARZ_CUTOFF) cycle
                val = eri_get(p,q,r,s)
                c = c + 1
                cPK_pq(c) = pq
                cPK_rs(c) = rs
                cPK_val(c) = val
             enddo
          enddo
       enddo
    enddo
    !$omp end parallel do
    deallocate(cnt,off)
    print *,"DIAG: build_coulomb_store(packed) visited=",dbg_total," skipped=",dbg_skipped, &
            " terms=",cPK_n," (vs nConts^2/2=",coulomb_npairs,")"
end subroutine build_coulomb_pk_list

module subroutine build_coulomb_store(nConts, Ptot, J)
    use omp_lib, only: omp_get_thread_num, omp_get_num_threads
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Ptot(nConts,nConts)
    real(8),intent(out) :: J(nConts,nConts)
    integer(8) :: t
    integer :: p,q,pq
    real(8),allocatable :: D_vec(:),J_vec(:)
    real(8),allocatable :: J_vec_local(:)

    if (.not. coulomb_list_built) then
       call build_coulomb_pk_list(nConts)
       coulomb_list_built = .true.
    endif

    allocate(D_vec(coulomb_npairs),J_vec(coulomb_npairs))

    do p = 1,nConts
       do q = 1,p
          pq = p*(p-1)/2 + q
          if (p .eq. q) then
             D_vec(pq) = Ptot(p,q)
          else
             D_vec(pq) = 2.0d0*Ptot(p,q)
          endif
       enddo
    enddo

    J_vec = 0
    !$omp parallel default(shared) private(J_vec_local)
    allocate(J_vec_local(coulomb_npairs))
    J_vec_local = 0.0d0
    !$omp do schedule(static)
    do t = 1,cPK_n
       J_vec_local(cPK_pq(t)) = J_vec_local(cPK_pq(t)) + cPK_val(t)*D_vec(cPK_rs(t))
       if (cPK_rs(t) .ne. cPK_pq(t)) then
          J_vec_local(cPK_rs(t)) = J_vec_local(cPK_rs(t)) + cPK_val(t)*D_vec(cPK_pq(t))
       endif
    enddo
    !$omp end do
    block
       integer :: merge_tid, merge_nthreads
       merge_nthreads = omp_get_num_threads()
       do merge_tid = 0, merge_nthreads-1
          !$omp barrier
          if (omp_get_thread_num() .eq. merge_tid) then
             J_vec = J_vec + J_vec_local
          endif
       enddo
    end block
    deallocate(J_vec_local)
    !$omp end parallel

    do p = 1,nConts
       do q = 1,p
          pq = p*(p-1)/2 + q
          J(p,q) = J_vec(pq)
          J(q,p) = J_vec(pq)
       enddo
    enddo

    deallocate(D_vec,J_vec)
end subroutine build_coulomb_store

module subroutine build_coulomb_store_batch(nConts, nbatch, Ptot, J)
    use omp_lib, only: omp_get_thread_num, omp_get_num_threads
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Ptot(nConts,nConts,nbatch)
    real(8),intent(out) :: J(nConts,nConts,nbatch)
    integer(8) :: t
    integer :: p,q,pq,m
    real(8),allocatable :: D_vec(:,:),J_vec(:,:)
    real(8),allocatable :: J_vec_local(:,:)

    if (.not. coulomb_list_built) then
       call build_coulomb_pk_list(nConts)
       coulomb_list_built = .true.
    endif

    allocate(D_vec(coulomb_npairs,nbatch),J_vec(coulomb_npairs,nbatch))

    do m = 1,nbatch
       do p = 1,nConts
          do q = 1,p
             pq = p*(p-1)/2 + q
             if (p .eq. q) then
                D_vec(pq,m) = Ptot(p,q,m)
             else
                D_vec(pq,m) = 2.0d0*Ptot(p,q,m)
             endif
          enddo
       enddo
    enddo

    J_vec = 0.0d0
    !$omp parallel default(shared) private(J_vec_local,m)
    allocate(J_vec_local(coulomb_npairs,nbatch))
    J_vec_local = 0.0d0
    !$omp do schedule(static)
    do t = 1,cPK_n
       do m = 1,nbatch
          J_vec_local(cPK_pq(t),m) = J_vec_local(cPK_pq(t),m) + cPK_val(t)*D_vec(cPK_rs(t),m)
          if (cPK_rs(t) .ne. cPK_pq(t)) then
             J_vec_local(cPK_rs(t),m) = J_vec_local(cPK_rs(t),m) + cPK_val(t)*D_vec(cPK_pq(t),m)
          endif
       enddo
    enddo
    !$omp end do
    block
       integer :: merge_tid, merge_nthreads
       merge_nthreads = omp_get_num_threads()
       do merge_tid = 0, merge_nthreads-1
          !$omp barrier
          if (omp_get_thread_num() .eq. merge_tid) then
             J_vec = J_vec + J_vec_local
          endif
       enddo
    end block
    deallocate(J_vec_local)
    !$omp end parallel

    do m = 1,nbatch
       do p = 1,nConts
          do q = 1,p
             pq = p*(p-1)/2 + q
             J(p,q,m) = J_vec(pq,m)
             J(q,p,m) = J_vec(pq,m)
          enddo
       enddo
    enddo

    deallocate(D_vec,J_vec)
end subroutine build_coulomb_store_batch

module subroutine integrals_build_coulomb_batch(nConts, nbatch, Ptot, J)
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Ptot(nConts,nConts,nbatch)
    real(8),intent(out) :: J(nConts,nConts,nbatch)
    integer :: m

    if (direct_mode) then
       block
          integer(8),parameter :: acc_budget_bytes = 128_8*1024_8*1024_8
          integer :: dchunk, cstart, cend
          dchunk = int(max(1_8, acc_budget_bytes / &
                    (int(nConts,8)*int(nConts,8)*8_8)))
          dchunk = max(1, min(nbatch, dchunk))
          cstart = 1
          do while (cstart .le. nbatch)
             cend = min(nbatch, cstart+dchunk-1)
             call build_coulomb_direct(nConts, cend-cstart+1, &
                                       Ptot(:,:,cstart:cend), J(:,:,cstart:cend))
             cstart = cend + 1
          enddo
       end block
    else
       call build_coulomb_store_batch(nConts, nbatch, Ptot, J)
    endif
end subroutine integrals_build_coulomb_batch

subroutine build_coulomb_direct_1(nConts, Ptot, J, is_incremental)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Ptot(nConts,nConts,1)
    real(8),intent(out) :: J(nConts,nConts,1)
    logical,intent(in),optional :: is_incremental
    if (present(is_incremental)) then
       call build_coulomb_direct(nConts, 1, Ptot, J, is_incremental)
    else
       call build_coulomb_direct(nConts, 1, Ptot, J)
    endif
end subroutine build_coulomb_direct_1

module subroutine build_coulomb_direct(nConts, nbatch, Ptot, J, is_incremental)
    use omp_lib, only: omp_get_thread_num, omp_get_num_threads
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Ptot(nConts,nConts,nbatch)
    real(8),intent(out) :: J(nConts,nConts,nbatch)
    logical,intent(in),optional :: is_incremental
    logical :: incremental_feed
    real(8) :: cut_now

    integer :: ijsh,klsh,si,sj,sk,sl,di,dj,dk,dl
    integer :: is,js,ks,ls,num,ii
    integer :: shls(4)
    real(8),allocatable :: buf2e(:,:,:,:)
    real(8),allocatable :: J_local(:,:,:)
    integer :: m
    integer :: p,q,r,s,e1,e2,e3,e4
    integer :: a1,a2,a3,a4
    real(8) :: val
    real(8),allocatable :: dmax_shell(:,:)
    integer,allocatable :: ao_offset(:),pq_min_shell(:),pq_max_shell(:)
    integer :: e1t,e2t,pqv
    integer(8) :: n_visit,n_cut_sw,n_cut_dn,n_call
    integer(8) :: n_tight(0:15)
    logical :: tightness_stats
    character(len=8) :: ts_env
    integer :: ts_stat, ib

    n_visit = 0; n_cut_sw = 0; n_cut_dn = 0; n_call = 0
    n_tight = 0
    ts_env = ""
    call get_environment_variable('ENGINE_JK_STATS', ts_env, status=ts_stat)
    tightness_stats = (ts_stat .eq. 0 .and. trim(ts_env) .eq. '2')
    J = 0
    incremental_feed = present(is_incremental)
    if (incremental_feed) incremental_feed = is_incremental
    cut_now = merge(density_screen_cutoff_incr_j, density_screen_cutoff, incremental_feed)
    block
      real(8) :: t0,t1
      call cpu_time(t0)
    allocate(dmax_shell(0:nBases-1,0:nBases-1))
    block
       real(8),allocatable :: Pmax(:,:)
       integer :: mb
       allocate(Pmax(nConts,nConts))
       Pmax = abs(Ptot(:,:,1))
       do mb = 2,nbatch
          Pmax = max(Pmax, abs(Ptot(:,:,mb)))
       enddo
       call compute_shell_density_bound(nConts, Pmax, dmax_shell)
       deallocate(Pmax)
    end block
    call build_significant_pairs()
      call cpu_time(t1)
      if (tightness_stats) write(6,'(a,f8.4,a)') ' SERIAL1 (density_bound+sig_pairs): ',t1-t0,' s'
    end block

    allocate(ao_offset(0:nBases-1))
    num = 0
    do si = 0,nBases-1
       ao_offset(si) = num
       num = num + cgto_engine(si,bas)
    enddo
    block
      real(8) :: t0,t1
      call cpu_time(t0)
    allocate(pq_min_shell(0:n_sig_pairs-1),pq_max_shell(0:n_sig_pairs-1))
    do ijsh = 0,n_sig_pairs-1
       si = sig_pair_ishl(ijsh); sj = sig_pair_jshl(ijsh)
       di = cgto_engine(si,bas); dj = cgto_engine(sj,bas)
       pq_min_shell(ijsh) = huge(1)
       pq_max_shell(ijsh) = -1
       do e1t = ao_offset(si), ao_offset(si)+di-1
          do e2t = ao_offset(sj), ao_offset(sj)+dj-1
             if (e1t .ge. e2t) then
                pqv = e1t*(e1t+1)/2 + e2t
                pq_min_shell(ijsh) = min(pq_min_shell(ijsh),pqv)
                pq_max_shell(ijsh) = max(pq_max_shell(ijsh),pqv)
             endif
          enddo
       enddo
    enddo
      call cpu_time(t1)
      if (tightness_stats) write(6,'(a,f8.4,a)') ' SERIAL2 (pq_min/max_shell): ',t1-t0,' s'
    end block

    !$omp parallel default(shared) private(si,sj,di,dj,klsh,sk,sl,dk,dl,shls,buf2e) &
    !$omp&   private(is,js,ks,ls,p,q,r,s,e1,e2,e3,e4,val,a1,a2,a3,a4) &
    !$omp&   private(J_local,m) reduction(+:n_visit,n_cut_sw,n_cut_dn,n_call,n_tight)
    allocate(J_local(nConts,nConts,nbatch))
    J_local = 0.0d0
    !$omp do schedule(static,1)
    do ijsh = 0, n_sig_pairs-1
       si = sig_pair_ishl(ijsh)
       sj = sig_pair_jshl(ijsh)
       di = cgto_engine(si, bas)
       dj = cgto_engine(sj, bas)
       do klsh = 0, ijsh
          sk = sig_pair_ishl(klsh)
          sl = sig_pair_jshl(klsh)
          n_visit = n_visit + 1
          if (schwarz_bound(si,sj)*schwarz_bound(sk,sl) .lt. SCHWARZ_CUTOFF) then
             n_cut_sw = n_cut_sw + 1
             cycle
          endif
          if (schwarz_bound(si,sj)*schwarz_bound(sk,sl) &
              *max(dmax_shell(si,sj),dmax_shell(sk,sl)) .lt. cut_now) then
             n_cut_dn = n_cut_dn + 1
             cycle
          endif
          n_call = n_call + 1
          dk = cgto_engine(sk, bas)
          dl = cgto_engine(sl, bas)
          shls(1) = si; shls(2) = sj; shls(3) = sk; shls(4) = sl
          allocate(buf2e(di,dj,dk,dl))
          call twoe_engine(buf2e, shls, atm, size(atm,2), bas, nBases, env, int2e_opt)

          if (tightness_stats) then
             block
                real(8) :: amax, ratio
                integer :: bkt
                amax = maxval(abs(buf2e))
                if (amax .gt. 0.0d0) then
                   ratio = schwarz_bound(si,sj)*schwarz_bound(sk,sl)/amax
                   bkt = min(15, max(0, int(log10(max(ratio,1.0d0)))))
                else
                   bkt = 15
                endif
                n_tight(bkt) = n_tight(bkt) + 1
             end block
          endif

          is = ao_offset(si); js = ao_offset(sj); ks = ao_offset(sk); ls = ao_offset(sl)

          if (norvec_is_identity .and. klsh .ne. ijsh &
              .and. is .gt. js+dj-1 .and. ks .gt. ls+dl-1 &
              .and. pq_max_shell(klsh) .lt. pq_min_shell(ijsh)) then
             do p = 1,di
                a1 = is+p
                do q = 1,dj
                   a2 = js+q
                   do r = 1,dk
                      a3 = ks+r
                      do s = 1,dl
                         a4 = ls+s
                         val = buf2e(p,q,r,s)
                         do m = 1,nbatch
                         J_local(a1,a2,m) = J_local(a1,a2,m) + val*Ptot(a3,a4,m)
                         J_local(a2,a1,m) = J_local(a2,a1,m) + val*Ptot(a3,a4,m)
                         J_local(a1,a2,m) = J_local(a1,a2,m) + val*Ptot(a4,a3,m)
                         J_local(a2,a1,m) = J_local(a2,a1,m) + val*Ptot(a4,a3,m)
                         J_local(a3,a4,m) = J_local(a3,a4,m) + val*Ptot(a1,a2,m)
                         J_local(a4,a3,m) = J_local(a4,a3,m) + val*Ptot(a1,a2,m)
                         J_local(a3,a4,m) = J_local(a3,a4,m) + val*Ptot(a2,a1,m)
                         J_local(a4,a3,m) = J_local(a4,a3,m) + val*Ptot(a2,a1,m)
                         enddo
                      enddo
                   enddo
                enddo
             enddo
          else if (norvec_is_identity) then
             do p = 1,di
                do q = 1,dj
                   do r = 1,dk
                      do s = 1,dl
                         e1 = is+p-1; e2 = js+q-1; e3 = ks+r-1; e4 = ls+s-1
                         val = buf2e(p,q,r,s)
                         if (is_canonical_quartet(e1,e2,e3,e4)) then
                            do m = 1,nbatch
                            call accumulate_quartet_J(e1,e2,e3,e4,val,nConts,Ptot(:,:,m),J_local(:,:,m))
                            enddo
                         endif
                         if (klsh .ne. ijsh) then
                            if (is_canonical_quartet(e3,e4,e1,e2)) then
                               do m = 1,nbatch
                               call accumulate_quartet_J(e3,e4,e1,e2,val,nConts,Ptot(:,:,m),J_local(:,:,m))
                               enddo
                            endif
                         endif
                      enddo
                   enddo
                enddo
             enddo
          else
          do p = 1,di
             do q = 1,dj
                do r = 1,dk
                   do s = 1,dl
                      e1 = is+p-1; e2 = js+q-1; e3 = ks+r-1; e4 = ls+s-1
                      val = buf2e(p,q,r,s)*NorVEC(e1+1)*NorVEC(e2+1)*NorVEC(e3+1)*NorVEC(e4+1)
                      if (is_canonical_quartet(e1,e2,e3,e4)) then
                         do m = 1,nbatch
                         call accumulate_quartet_J(e1,e2,e3,e4,val,nConts,Ptot(:,:,m),J_local(:,:,m))
                         enddo
                      endif
                      if (klsh .ne. ijsh) then
                         if (is_canonical_quartet(e3,e4,e1,e2)) then
                            do m = 1,nbatch
                            call accumulate_quartet_J(e3,e4,e1,e2,val,nConts,Ptot(:,:,m),J_local(:,:,m))
                            enddo
                         endif
                      endif
                   enddo
                enddo
             enddo
          enddo
          endif
          deallocate(buf2e)
       enddo
    enddo
    !$omp end do
    block
       integer :: merge_tid, merge_nthreads
       merge_nthreads = omp_get_num_threads()
       do merge_tid = 0, merge_nthreads-1
          !$omp barrier
          if (omp_get_thread_num() .eq. merge_tid) then
             J = J + J_local
          endif
       enddo
    end block
    deallocate(J_local)
    !$omp end parallel
    block
       character(len=8) :: stats_env
       integer :: stats_stat
       call get_environment_variable('ENGINE_JK_STATS', stats_env, status=stats_stat)
       if (tightness_stats) then
          write(6,'(a)') ' JTIGHT  Schwarz bound / actual max|(ij|kl)|, per decade:'
          do ib = 0,15
             if (n_tight(ib) .gt. 0) write(6,'(a,i2,a,i12)') &
                '   >=1e',ib,' :',n_tight(ib)
          enddo
          flush(6)
       endif
       if (stats_stat .eq. 0 .and. (trim(stats_env) .eq. '1' .or. trim(stats_env) .eq. '2')) then
          write(6,'(a,i4,a,i12,a,i12,a,i12,a,i12,a,f6.2,a)') &
             ' JSTATS pairs=',n_sig_pairs,' visited=',n_visit, &
             ' cut_schwarz=',n_cut_sw,' cut_density=',n_cut_dn, &
             ' cint_calls=',n_call,' (',100.0d0*real(n_call,8)/max(1.0d0,real(n_visit,8)),'% survive)'
          flush(6)
       endif
    end block
    deallocate(dmax_shell)
    deallocate(ao_offset,pq_min_shell,pq_max_shell)
end subroutine build_coulomb_direct

module logical function jk_fusion_active() result(ok)
    implicit none
    ok = direct_mode .and. (.not. engine_use_df_j) .and. (.not. engine_use_df_k)
end function jk_fusion_active

subroutine jk_fused_core(nConts, nbatch, Ptot, Da, Db, J, Ka, Kb, is_incremental, restricted)
    use omp_lib, only: omp_get_thread_num, omp_get_num_threads
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Ptot(nConts,nConts,nbatch)
    real(8),intent(in) :: Da(nConts,nConts,nbatch), Db(nConts,nConts,nbatch)
    real(8),intent(out) :: J(nConts,nConts,nbatch)
    real(8),intent(out) :: Ka(nConts,nConts,nbatch), Kb(nConts,nConts,nbatch)
    logical,intent(in) :: is_incremental
    logical,intent(in) :: restricted

    integer :: ijsh,klsh,si,sj,sk,sl,di,dj,dk,dl
    integer :: is,js,ks,ls,num,m
    integer :: shls(4)
    real(8),allocatable :: buf2e(:,:,:,:)
    real(8),allocatable :: J_local(:,:,:), Ka_local(:,:,:), Kb_local(:,:,:)
    real(8),allocatable :: Ptt(:,:,:), Dat(:,:,:), Dbt(:,:,:)
    real(8),allocatable :: Jt(:,:,:), Kat(:,:,:), Kbt(:,:,:)
    integer :: tp,tq,tm
    integer :: p,q,r,s,e1,e2,e3,e4
    real(8) :: val, sw, bj, bk, cut_now
    real(8) :: nrm1, nrm12, nrm123
    integer :: pq_idx, rs_idx
    logical :: bra_ok, ket_ok
    real(8),allocatable :: dmaxJ(:,:), dmaxK(:,:), Dsum(:,:), Pmax(:,:)
    integer,allocatable :: ao_offset(:)
    logical :: keepJ, keepK
    integer,allocatable :: pq_min_shell(:),pq_max_shell(:)
    integer :: e1t,e2t,pqv,a1,a2,a3,a4
    integer(8) :: fs_visit,fs_sw,fs_dn,fs_call,fs_gen,fs_genel
    logical :: use_blk
    real(8),allocatable :: Jh_local(:,:), Kah_local(:,:), Kbh_local(:,:)
    real(8),allocatable :: bPij(:,:),bJij(:,:)
    integer :: mxd
    real(8),allocatable :: Ppk(:), Jpk_local(:)
    integer,allocatable :: pk_off(:)
    real(8),allocatable :: Dsi(:,:),Dsj(:,:),Esi(:,:),Esj(:,:),Ksi(:,:),Ksj(:,:),Lsi(:,:),Lsj(:,:)
    integer :: o, cl, ck, col, npk
    real(8) :: fJ, fK, fac
    integer :: pp,qq,rr,ss
    real(8) :: v,tkl,pk,cjl,cjk,sjk,sjl

    J = 0.0d0
    Ka = 0.0d0
    Kb = 0.0d0

    call build_significant_pairs()

    allocate(dmaxJ(0:nBases-1,0:nBases-1), dmaxK(0:nBases-1,0:nBases-1))
    allocate(Pmax(nConts,nConts), Dsum(nConts,nConts))
    Pmax = abs(Ptot(:,:,1))
    Dsum = abs(Da(:,:,1)) + abs(Db(:,:,1))
    do m = 2,nbatch
       Pmax = max(Pmax, abs(Ptot(:,:,m)))
       Dsum = max(Dsum, abs(Da(:,:,m)) + abs(Db(:,:,m)))
    enddo
    call compute_shell_density_bound(nConts, Pmax, dmaxJ)
    call compute_shell_density_bound(nConts, Dsum, dmaxK)
    deallocate(Pmax, Dsum)

    use_blk = (nbatch .eq. 1) .and. norvec_is_identity
    if (use_blk) use_blk = near_symmetric(Ptot(:,:,1))
    if (use_blk) use_blk = near_symmetric(Da(:,:,1))
    if (use_blk .and. .not. restricted) use_blk = near_symmetric(Db(:,:,1))
    block
       character(len=8) :: ebk
       call get_environment_variable('ENGINE_JK_BLOCK', ebk)
       if (trim(ebk) .eq. '0') use_blk = .false.
    end block
    mxd = 1
    do si = 0,nBases-1
       mxd = max(mxd, cgto_engine(si,bas))
    enddo
    allocate(Ptt(nbatch,nConts,nConts), Dat(nbatch,nConts,nConts), Dbt(nbatch,nConts,nConts))
    allocate(Jt(nbatch,nConts,nConts), Kat(nbatch,nConts,nConts), Kbt(nbatch,nConts,nConts))
    do tq = 1,nConts
       do tp = 1,nConts
          do tm = 1,nbatch
             Ptt(tm,tp,tq) = Ptot(tp,tq,tm)
             Dat(tm,tp,tq) = Da(tp,tq,tm)
             Dbt(tm,tp,tq) = Db(tp,tq,tm)
          enddo
       enddo
    enddo
    if (use_blk) then
       Ptt(1,:,:) = 0.5d0*(Ptt(1,:,:) + transpose(Ptt(1,:,:)))
       Dat(1,:,:) = 0.5d0*(Dat(1,:,:) + transpose(Dat(1,:,:)))
       Dbt(1,:,:) = 0.5d0*(Dbt(1,:,:) + transpose(Dbt(1,:,:)))
    endif
    Jt = 0.0d0
    Kat = 0.0d0
    Kbt = 0.0d0

    allocate(ao_offset(0:nBases-1))
    num = 0
    do si = 0,nBases-1
       ao_offset(si) = num
       num = num + cgto_engine(si,bas)
    enddo
    allocate(pk_off(0:max(n_sig_pairs,1)))
    pk_off(0) = 0
    do ijsh = 0,n_sig_pairs-1
       pk_off(ijsh+1) = pk_off(ijsh) + cgto_engine(sig_pair_ishl(ijsh),bas)*cgto_engine(sig_pair_jshl(ijsh),bas)
    enddo
    npk = pk_off(n_sig_pairs)
    if (use_blk) then
       allocate(Ppk(npk))
       do ijsh = 0,n_sig_pairs-1
          si = sig_pair_ishl(ijsh); sj = sig_pair_jshl(ijsh)
          di = cgto_engine(si,bas); dj = cgto_engine(sj,bas)
          do q = 1,dj
             do p = 1,di
                Ppk(pk_off(ijsh)+p+di*(q-1)) = Ptt(1,ao_offset(si)+p,ao_offset(sj)+q)
             enddo
          enddo
       enddo
    endif
    allocate(pq_min_shell(0:n_sig_pairs-1),pq_max_shell(0:n_sig_pairs-1))
    do ijsh = 0,n_sig_pairs-1
       si = sig_pair_ishl(ijsh); sj = sig_pair_jshl(ijsh)
       di = cgto_engine(si,bas); dj = cgto_engine(sj,bas)
       pq_min_shell(ijsh) = huge(1)
       pq_max_shell(ijsh) = -1
       do e1t = ao_offset(si), ao_offset(si)+di-1
          do e2t = ao_offset(sj), ao_offset(sj)+dj-1
             if (e1t .ge. e2t) then
                pqv = e1t*(e1t+1)/2 + e2t
                pq_min_shell(ijsh) = min(pq_min_shell(ijsh),pqv)
                pq_max_shell(ijsh) = max(pq_max_shell(ijsh),pqv)
             endif
          enddo
       enddo
    enddo

    fs_visit = 0; fs_sw = 0; fs_dn = 0; fs_call = 0; fs_gen = 0; fs_genel = 0
    !$omp parallel default(shared) private(si,sj,di,dj,klsh,sk,sl,dk,dl,shls,buf2e) &
    !$omp&   private(is,js,ks,ls,p,q,r,s,e1,e2,e3,e4,val,sw,bj,bk,cut_now,keepJ,keepK) &
    !$omp&   private(nrm1,nrm12,nrm123,pq_idx,rs_idx,bra_ok,ket_ok,a1,a2,a3,a4,m) &
    !$omp&   private(J_local,Ka_local,Kb_local) reduction(+:fs_visit,fs_sw,fs_dn,fs_call,fs_gen,fs_genel) &
    !$omp&   private(Jh_local,Kah_local,Kbh_local,bPij,bJij,pp,qq,rr,ss,v,tkl,pk,cjl,cjk,sjk,sjl) &
    !$omp&   private(Jpk_local,Dsi,Dsj,Esi,Esj,Ksi,Ksj,Lsi,Lsj,o,cl,ck,col,fJ,fK,fac)
    allocate(J_local(nbatch,nConts,nConts), Ka_local(nbatch,nConts,nConts), &
             Kb_local(nbatch,nConts,nConts))
    J_local = 0.0d0
    Ka_local = 0.0d0
    if (.not. restricted) Kb_local = 0.0d0
    if (use_blk) then
       allocate(Jh_local(nConts,nConts), Kah_local(nConts,nConts))
       Jh_local = 0.0d0; Kah_local = 0.0d0
       allocate(bPij(mxd,mxd),bJij(mxd,mxd),Jpk_local(npk))
       Jpk_local = 0.0d0
       allocate(Dsi(mxd,nConts),Dsj(mxd,nConts),Ksi(mxd,nConts),Ksj(mxd,nConts))
       if (.not. restricted) then
          allocate(Kbh_local(nConts,nConts)); Kbh_local = 0.0d0
          allocate(Esi(mxd,nConts),Esj(mxd,nConts),Lsi(mxd,nConts),Lsj(mxd,nConts))
       endif
    endif
    !$omp do schedule(static,1)
    do ijsh = 0, n_sig_pairs-1
       si = sig_pair_ishl(ijsh)
       sj = sig_pair_jshl(ijsh)
       di = cgto_engine(si, bas)
       dj = cgto_engine(sj, bas)
       if (use_blk) then
          is = ao_offset(si); js = ao_offset(sj)
          do col = 1,nConts
             Dsi(1:di,col) = Dat(1,is+1:is+di,col)
             Dsj(1:dj,col) = Dat(1,js+1:js+dj,col)
          enddo
          Ksi(1:di,:) = 0.0d0; Ksj(1:dj,:) = 0.0d0
          if (.not. restricted) then
             do col = 1,nConts
                Esi(1:di,col) = Dbt(1,is+1:is+di,col)
                Esj(1:dj,col) = Dbt(1,js+1:js+dj,col)
             enddo
             Lsi(1:di,:) = 0.0d0; Lsj(1:dj,:) = 0.0d0
          endif
          o = pk_off(ijsh)
          do qq = 1,dj
             do pp = 1,di
                bPij(pp,qq) = Ppk(o+pp+di*(qq-1))
             enddo
          enddo
          bJij(1:di,1:dj) = 0.0d0
       endif
       do klsh = 0, ijsh
          sk = sig_pair_ishl(klsh)
          sl = sig_pair_jshl(klsh)
          sw = schwarz_bound(si,sj)*schwarz_bound(sk,sl)
          fs_visit = fs_visit + 1
          if (sw .lt. SCHWARZ_CUTOFF) then
             fs_sw = fs_sw + 1
             cycle
          endif
          bj = sw*max(dmaxJ(si,sj),dmaxJ(sk,sl))
          bk = sw*max(max(dmaxK(si,sk),dmaxK(sj,sl)), &
                      max(dmaxK(si,sl),dmaxK(sj,sk)))
          cut_now = merge(density_screen_cutoff_incr, density_screen_cutoff, is_incremental)
          keepJ = (bj .ge. cut_now)
          keepK = (bk .ge. cut_now)
          if (.not. (keepJ .or. keepK)) then
             fs_dn = fs_dn + 1
             cycle
          endif
          fs_call = fs_call + 1
          dk = cgto_engine(sk, bas)
          dl = cgto_engine(sl, bas)
          shls(1) = si; shls(2) = sj; shls(3) = sk; shls(4) = sl
          allocate(buf2e(di,dj,dk,dl))
          call twoe_engine(buf2e, shls, atm, size(atm,2), bas, nBases, env, int2e_opt)
          is = ao_offset(si); js = ao_offset(sj); ks = ao_offset(sk); ls = ao_offset(sl)
          if (use_blk) then
             o = pk_off(klsh)
             fac = 1.0d0
             if (si .eq. sj) fac = 0.5d0*fac
             if (sk .eq. sl) fac = 0.5d0*fac
             if (klsh .eq. ijsh) fac = 0.5d0*fac
             fJ = fac*merge(1.0d0, 0.0d0, keepJ)
             fK = fac*merge(1.0d0, 0.0d0, keepK)
             do ss = 1,dl
                cl = ls+ss
                do rr = 1,dk
                   ck = ks+rr
                   tkl = 0
                   pk = fJ*Ppk(o+rr+dk*(ss-1))
                   do qq = 1,dj
                      cjl = fK*Dsj(qq,cl); cjk = fK*Dsj(qq,ck)
                      sjk = 0; sjl = 0
                      do pp = 1,di
                         v = buf2e(pp,qq,rr,ss)
                         bJij(pp,qq) = bJij(pp,qq) + v*pk
                         tkl = tkl + v*bPij(pp,qq)
                         Ksi(pp,ck) = Ksi(pp,ck) + v*cjl
                         sjk = sjk + v*Dsi(pp,cl)
                         Ksi(pp,cl) = Ksi(pp,cl) + v*cjk
                         sjl = sjl + v*Dsi(pp,ck)
                      enddo
                      Ksj(qq,ck) = Ksj(qq,ck) + fK*sjk
                      Ksj(qq,cl) = Ksj(qq,cl) + fK*sjl
                      if (.not. restricted) then
                         cjl = fK*Esj(qq,cl); cjk = fK*Esj(qq,ck)
                         sjk = 0; sjl = 0
                         do pp = 1,di
                            v = buf2e(pp,qq,rr,ss)
                            Lsi(pp,ck) = Lsi(pp,ck) + v*cjl
                            sjk = sjk + v*Esi(pp,cl)
                            Lsi(pp,cl) = Lsi(pp,cl) + v*cjk
                            sjl = sjl + v*Esi(pp,ck)
                         enddo
                         Lsj(qq,ck) = Lsj(qq,ck) + fK*sjk
                         Lsj(qq,cl) = Lsj(qq,cl) + fK*sjl
                      endif
                   enddo
                   Jpk_local(o+rr+dk*(ss-1)) = Jpk_local(o+rr+dk*(ss-1)) + 2.0d0*fJ*tkl
                enddo
             enddo
          else if (norvec_is_identity .and. klsh .ne. ijsh &
              .and. is .gt. js+dj-1 .and. ks .gt. ls+dl-1 &
              .and. pq_max_shell(klsh) .lt. pq_min_shell(ijsh)) then
             do p = 1,di
                a1 = is+p
                do q = 1,dj
                   a2 = js+q
                   do r = 1,dk
                      a3 = ks+r
                      do s = 1,dl
                         a4 = ls+s
                         val = buf2e(p,q,r,s)
                         if (keepJ) then
                            do m = 1,nbatch
                               J_local(m,a1,a2) = J_local(m,a1,a2) + val*Ptt(m,a3,a4)
                               J_local(m,a2,a1) = J_local(m,a2,a1) + val*Ptt(m,a3,a4)
                               J_local(m,a1,a2) = J_local(m,a1,a2) + val*Ptt(m,a4,a3)
                               J_local(m,a2,a1) = J_local(m,a2,a1) + val*Ptt(m,a4,a3)
                               J_local(m,a3,a4) = J_local(m,a3,a4) + val*Ptt(m,a1,a2)
                               J_local(m,a4,a3) = J_local(m,a4,a3) + val*Ptt(m,a1,a2)
                               J_local(m,a3,a4) = J_local(m,a3,a4) + val*Ptt(m,a2,a1)
                               J_local(m,a4,a3) = J_local(m,a4,a3) + val*Ptt(m,a2,a1)
                            enddo
                         endif
                         if (keepK) then
                            do m = 1,nbatch
                               Ka_local(m,a1,a3) = Ka_local(m,a1,a3) + val*Dat(m,a2,a4)
                               Ka_local(m,a2,a3) = Ka_local(m,a2,a3) + val*Dat(m,a1,a4)
                               Ka_local(m,a1,a4) = Ka_local(m,a1,a4) + val*Dat(m,a2,a3)
                               Ka_local(m,a2,a4) = Ka_local(m,a2,a4) + val*Dat(m,a1,a3)
                               Ka_local(m,a3,a1) = Ka_local(m,a3,a1) + val*Dat(m,a4,a2)
                               Ka_local(m,a4,a1) = Ka_local(m,a4,a1) + val*Dat(m,a3,a2)
                               Ka_local(m,a3,a2) = Ka_local(m,a3,a2) + val*Dat(m,a4,a1)
                               Ka_local(m,a4,a2) = Ka_local(m,a4,a2) + val*Dat(m,a3,a1)
                            enddo
                            if (.not. restricted) then
                               do m = 1,nbatch
                                  Kb_local(m,a1,a3) = Kb_local(m,a1,a3) + val*Dbt(m,a2,a4)
                                  Kb_local(m,a2,a3) = Kb_local(m,a2,a3) + val*Dbt(m,a1,a4)
                                  Kb_local(m,a1,a4) = Kb_local(m,a1,a4) + val*Dbt(m,a2,a3)
                                  Kb_local(m,a2,a4) = Kb_local(m,a2,a4) + val*Dbt(m,a1,a3)
                                  Kb_local(m,a3,a1) = Kb_local(m,a3,a1) + val*Dbt(m,a4,a2)
                                  Kb_local(m,a4,a1) = Kb_local(m,a4,a1) + val*Dbt(m,a3,a2)
                                  Kb_local(m,a3,a2) = Kb_local(m,a3,a2) + val*Dbt(m,a4,a1)
                                  Kb_local(m,a4,a2) = Kb_local(m,a4,a2) + val*Dbt(m,a3,a1)
                               enddo
                            endif
                         endif
                      enddo
                   enddo
                enddo
             enddo
          else
          fs_gen = fs_gen + 1; fs_genel = fs_genel + di*dj*dk*dl
          do p = 1,di
             e1 = is+p-1
             nrm1 = NorVEC(e1+1)
             do q = 1,dj
                e2 = js+q-1
                nrm12 = nrm1*NorVEC(e2+1)
                pq_idx = e1*(e1+1)/2 + e2
                bra_ok = (e1 .ge. e2)
                do r = 1,dk
                   e3 = ks+r-1
                   nrm123 = nrm12*NorVEC(e3+1)
                   do s = 1,dl
                      e4 = ls+s-1
                      rs_idx = e3*(e3+1)/2 + e4
                      ket_ok = (e3 .ge. e4)
                      val = buf2e(p,q,r,s)*nrm123*NorVEC(e4+1)
                      if (bra_ok .and. ket_ok .and. pq_idx .ge. rs_idx) then
                         call accumulate_quartet_jk(e1,e2,e3,e4,val,nConts,nbatch,Ptt,Dat,Dbt, &
                                                    J_local,Ka_local,Kb_local,keepJ,keepK,restricted)
                      endif
                      if (klsh .ne. ijsh) then
                         if (ket_ok .and. bra_ok .and. rs_idx .ge. pq_idx) then
                            call accumulate_quartet_jk(e3,e4,e1,e2,val,nConts,nbatch,Ptt,Dat,Dbt, &
                                                       J_local,Ka_local,Kb_local,keepJ,keepK,restricted)
                         endif
                      endif
                   enddo
                enddo
             enddo
          enddo
          endif
          deallocate(buf2e)
       enddo
       if (use_blk) then
          do col = 1,nConts
             Kah_local(is+1:is+di,col) = Kah_local(is+1:is+di,col) + Ksi(1:di,col)
             Kah_local(js+1:js+dj,col) = Kah_local(js+1:js+dj,col) + Ksj(1:dj,col)
          enddo
          if (.not. restricted) then
             do col = 1,nConts
                Kbh_local(is+1:is+di,col) = Kbh_local(is+1:is+di,col) + Lsi(1:di,col)
                Kbh_local(js+1:js+dj,col) = Kbh_local(js+1:js+dj,col) + Lsj(1:dj,col)
             enddo
          endif
          o = pk_off(ijsh)
          do qq = 1,dj
             do pp = 1,di
                Jpk_local(o+pp+di*(qq-1)) = Jpk_local(o+pp+di*(qq-1)) + 2.0d0*bJij(pp,qq)
             enddo
          enddo
       endif
    enddo
    !$omp end do
    if (use_blk) then
       do ijsh = 0,n_sig_pairs-1
          si = sig_pair_ishl(ijsh); sj = sig_pair_jshl(ijsh)
          di = cgto_engine(si,bas); dj = cgto_engine(sj,bas)
          o = pk_off(ijsh)
          do qq = 1,dj
             do pp = 1,di
                Jh_local(ao_offset(si)+pp,ao_offset(sj)+qq) = Jh_local(ao_offset(si)+pp,ao_offset(sj)+qq) &
                                                           + Jpk_local(o+pp+di*(qq-1))
             enddo
          enddo
       enddo
    endif
    block
       integer :: merge_tid, merge_nthreads
       merge_nthreads = omp_get_num_threads()
       do merge_tid = 0, merge_nthreads-1
          !$omp barrier
          if (omp_get_thread_num() .eq. merge_tid) then
             Jt = Jt + J_local
             Kat = Kat + Ka_local
             if (.not. restricted) Kbt = Kbt + Kb_local
             if (use_blk) then
                Jt(1,:,:) = Jt(1,:,:) + (Jh_local + transpose(Jh_local))
                Kat(1,:,:) = Kat(1,:,:) + (Kah_local + transpose(Kah_local))
                if (.not. restricted) Kbt(1,:,:) = Kbt(1,:,:) + (Kbh_local + transpose(Kbh_local))
             endif
          endif
       enddo
    end block
    deallocate(J_local,Ka_local,Kb_local)
    if (use_blk) then
       deallocate(Jh_local,Kah_local,bPij,bJij,Jpk_local,Dsi,Dsj,Ksi,Ksj)
       if (.not. restricted) deallocate(Kbh_local,Esi,Esj,Lsi,Lsj)
    endif
    !$omp end parallel

    do tq = 1,nConts
       do tp = 1,nConts
          do tm = 1,nbatch
             J(tp,tq,tm)  = Jt(tm,tp,tq)
             Ka(tp,tq,tm) = Kat(tm,tp,tq)
          enddo
       enddo
    enddo
    if (restricted) then
       Kb = Ka
    else
       do tq = 1,nConts
          do tp = 1,nConts
             do tm = 1,nbatch
                Kb(tp,tq,tm) = Kbt(tm,tp,tq)
             enddo
          enddo
       enddo
    endif

    deallocate(Ptt,Dat,Dbt,Jt,Kat,Kbt,pk_off)
    if (allocated(Ppk)) deallocate(Ppk)
    deallocate(dmaxJ,dmaxK,ao_offset,pq_min_shell,pq_max_shell)
    block
       character(len=8) :: fse
       integer :: fss
       call get_environment_variable('ENGINE_JK_STATS', fse, status=fss)
       if (fss .eq. 0 .and. trim(fse) .eq. '1') then
          write(6,'(a,l2,a,l2,a,i11,a,i11,a,i11,a,i11,a,i11,a,i12)') ' JKFUSED incr=',is_incremental,' block=',use_blk, &
             ' visited=',fs_visit,' cut_schwarz=',fs_sw,' cut_density=',fs_dn,' cint_calls=',fs_call, &
             ' general=',fs_gen,' general_elems=',fs_genel
          flush(6)
       endif
    end block

contains

    logical function near_symmetric(X)
    real(8),intent(in) :: X(:,:)
    real(8) :: amax, dmax
    integer :: a, b
    amax = maxval(abs(X))
    dmax = 0
    do b = 1,size(X,2)
       do a = b+1,size(X,1)
          dmax = max(dmax, abs(X(a,b) - X(b,a)))
       enddo
    enddo
    near_symmetric = (dmax .le. 1.0d-14*amax)
    end function near_symmetric

end subroutine jk_fused_core

subroutine jk_fused_core_1(nConts, Ptot, Da, Db, J, Ka, Kb, is_incremental)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Ptot(nConts,nConts)
    real(8),intent(in) :: Da(nConts,nConts), Db(nConts,nConts)
    real(8),intent(out) :: J(nConts,nConts)
    real(8),intent(out) :: Ka(nConts,nConts), Kb(nConts,nConts)
    logical,intent(in) :: is_incremental
    real(8),allocatable :: P3(:,:,:), A3(:,:,:), B3(:,:,:)
    real(8),allocatable :: J3(:,:,:), KA3(:,:,:), KB3(:,:,:)

    allocate(P3(nConts,nConts,1), A3(nConts,nConts,1), B3(nConts,nConts,1))
    allocate(J3(nConts,nConts,1), KA3(nConts,nConts,1), KB3(nConts,nConts,1))
    P3(:,:,1) = Ptot
    A3(:,:,1) = Da
    B3(:,:,1) = Db
    call jk_fused_core(nConts, 1, P3, A3, B3, J3, KA3, KB3, is_incremental, .false.)
    J  = J3(:,:,1)
    Ka = KA3(:,:,1)
    Kb = KB3(:,:,1)
    deallocate(P3,A3,B3,J3,KA3,KB3)
end subroutine jk_fused_core_1

module subroutine integrals_build_jk_batch(nConts, nbatch, D, J, K)
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: D(nConts,nConts,nbatch)
    real(8),intent(out) :: J(nConts,nConts,nbatch)
    real(8),intent(out) :: K(nConts,nConts,nbatch)
    real(8),allocatable :: Kdisc(:,:,:)
    integer :: cstart, cend, cchunk

    if (jk_fusion_active()) then
       block
          integer(8),parameter :: acc_budget_bytes = 128_8*1024_8*1024_8
          cchunk = int(max(1_8, acc_budget_bytes / &
                    (3_8*int(nConts,8)*int(nConts,8)*8_8)))
          cchunk = max(1, min(nbatch, cchunk))
       end block
       allocate(Kdisc(nConts,nConts,cchunk))
       cstart = 1
       do while (cstart .le. nbatch)
          cend = min(nbatch, cstart+cchunk-1)
          call jk_fused_core(nConts, cend-cstart+1, &
                             D(:,:,cstart:cend), D(:,:,cstart:cend), D(:,:,cstart:cend), &
                             J(:,:,cstart:cend), K(:,:,cstart:cend), &
                             Kdisc(:,:,1:cend-cstart+1), .false., .true.)
          cstart = cend + 1
       enddo
       deallocate(Kdisc)
    else
       allocate(Kdisc(nConts,nConts,nbatch))
       call integrals_build_coulomb_batch(nConts, nbatch, D, J)
       call integrals_build_exchange_batch(nConts, nbatch, D, D, K, Kdisc)
       deallocate(Kdisc)
    endif
end subroutine integrals_build_jk_batch

module subroutine integrals_build_jk_batch_uhf(nConts, nbatch, Ptot, Da, Db, J, Ka, Kb)
    implicit none
    integer,intent(in) :: nConts, nbatch
    real(8),intent(in) :: Ptot(nConts,nConts,nbatch)
    real(8),intent(in) :: Da(nConts,nConts,nbatch), Db(nConts,nConts,nbatch)
    real(8),intent(out) :: J(nConts,nConts,nbatch)
    real(8),intent(out) :: Ka(nConts,nConts,nbatch), Kb(nConts,nConts,nbatch)
    integer :: cstart, cend, cchunk

    if (jk_fusion_active()) then
       block
          integer(8),parameter :: acc_budget_bytes = 128_8*1024_8*1024_8
          cchunk = int(max(1_8, acc_budget_bytes / &
                    (3_8*int(nConts,8)*int(nConts,8)*8_8)))
          cchunk = max(1, min(nbatch, cchunk))
       end block
       cstart = 1
       do while (cstart .le. nbatch)
          cend = min(nbatch, cstart+cchunk-1)
          call jk_fused_core(nConts, cend-cstart+1, &
                             Ptot(:,:,cstart:cend), Da(:,:,cstart:cend), Db(:,:,cstart:cend), &
                             J(:,:,cstart:cend), Ka(:,:,cstart:cend), Kb(:,:,cstart:cend), &
                             .false., .false.)
          cstart = cend + 1
       enddo
    else
       call integrals_build_coulomb_batch(nConts, nbatch, Ptot, J)
       call integrals_build_exchange_batch(nConts, nbatch, Da, Db, Ka, Kb)
    endif
end subroutine integrals_build_jk_batch_uhf

module subroutine integrals_build_jk_fused(nConts, Ptot, Da, Db, J, Ka, Kb)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Ptot(nConts,nConts)
    real(8),intent(in) :: Da(nConts,nConts), Db(nConts,nConts)
    real(8),intent(out) :: J(nConts,nConts)
    real(8),intent(out) :: Ka(nConts,nConts), Kb(nConts,nConts)
    real(8),allocatable :: dP(:,:), dDa(:,:), dDb(:,:)
    real(8),allocatable :: dJ(:,:), dKa(:,:), dKb(:,:)
    logical :: do_full

    do_full = (.not. incr_fock_enabled) .or. (.not. incrf_has_prev) &
              .or. (incrf_since_full .ge. incr_full_period)

    if (do_full) then
       call jk_fused_core_1(nConts, Ptot, Da, Db, J, Ka, Kb, .false.)
       incrf_since_full = 0
    else
       allocate(dP(nConts,nConts), dDa(nConts,nConts), dDb(nConts,nConts))
       allocate(dJ(nConts,nConts), dKa(nConts,nConts), dKb(nConts,nConts))
       dP  = Ptot - (incrf_Da_prev + incrf_Db_prev)
       dDa = Da - incrf_Da_prev
       dDb = Db - incrf_Db_prev
       call jk_fused_core_1(nConts, dP, dDa, dDb, dJ, dKa, dKb, .true.)
       J  = incrf_J_prev  + dJ
       Ka = incrf_Ka_prev + dKa
       Kb = incrf_Kb_prev + dKb
       deallocate(dP,dDa,dDb,dJ,dKa,dKb)
       incrf_since_full = incrf_since_full + 1
    endif

    if (incr_fock_enabled) then
       if (.not. allocated(incrf_Da_prev)) then
          allocate(incrf_Da_prev(nConts,nConts), incrf_Db_prev(nConts,nConts))
          allocate(incrf_J_prev(nConts,nConts))
          allocate(incrf_Ka_prev(nConts,nConts), incrf_Kb_prev(nConts,nConts))
       endif
       incrf_Da_prev = Da
       incrf_Db_prev = Db
       incrf_J_prev  = J
       incrf_Ka_prev = Ka
       incrf_Kb_prev = Kb
       incrf_has_prev = .true.
    endif
end subroutine integrals_build_jk_fused

subroutine accumulate_quartet_jk(e1,e2,e3,e4,val,nConts,nbatch,Ptot,Da,Db,J,Ka,Kb,doJ,doK,restricted)
    implicit none
    integer,intent(in) :: e1,e2,e3,e4,nConts,nbatch
    real(8),intent(in) :: val
    real(8),intent(in) :: Ptot(nbatch,nConts,nConts), Da(nbatch,nConts,nConts), Db(nbatch,nConts,nConts)
    real(8),intent(inout) :: J(nbatch,nConts,nConts), Ka(nbatch,nConts,nConts), Kb(nbatch,nConts,nConts)
    logical,intent(in) :: doJ, doK, restricted
    logical :: s12,s34,sbk,n12,n34
    integer :: a1,a2,a3,a4,m

    a1 = e1+1; a2 = e2+1; a3 = e3+1; a4 = e4+1
    s12 = (e1 .eq. e2);  n12 = .not. s12
    s34 = (e3 .eq. e4);  n34 = .not. s34
    sbk = (e1 .eq. e3) .and. (e2 .eq. e4)

    if (doJ) then
       do m = 1,nbatch
          J(m,a1,a2) = J(m,a1,a2) + val*Ptot(m,a3,a4)
          if (n12) J(m,a2,a1) = J(m,a2,a1) + val*Ptot(m,a3,a4)
          if (n34) J(m,a1,a2) = J(m,a1,a2) + val*Ptot(m,a4,a3)
          if (n12 .and. n34) J(m,a2,a1) = J(m,a2,a1) + val*Ptot(m,a4,a3)
          if (.not. sbk) then
             J(m,a3,a4) = J(m,a3,a4) + val*Ptot(m,a1,a2)
             if (n34) J(m,a4,a3) = J(m,a4,a3) + val*Ptot(m,a1,a2)
             if (n12) J(m,a3,a4) = J(m,a3,a4) + val*Ptot(m,a2,a1)
             if (n12 .and. n34) J(m,a4,a3) = J(m,a4,a3) + val*Ptot(m,a2,a1)
          endif
       enddo
    endif

    if (doK) then
       do m = 1,nbatch
          Ka(m,a1,a3) = Ka(m,a1,a3) + val*Da(m,a2,a4)
          if (n12) Ka(m,a2,a3) = Ka(m,a2,a3) + val*Da(m,a1,a4)
          if (n34) Ka(m,a1,a4) = Ka(m,a1,a4) + val*Da(m,a2,a3)
          if (n12 .and. n34) Ka(m,a2,a4) = Ka(m,a2,a4) + val*Da(m,a1,a3)
          if (.not. sbk) then
             Ka(m,a3,a1) = Ka(m,a3,a1) + val*Da(m,a4,a2)
             if (n34) Ka(m,a4,a1) = Ka(m,a4,a1) + val*Da(m,a3,a2)
             if (n12) Ka(m,a3,a2) = Ka(m,a3,a2) + val*Da(m,a4,a1)
             if (n12 .and. n34) Ka(m,a4,a2) = Ka(m,a4,a2) + val*Da(m,a3,a1)
          endif
       enddo
       if (.not. restricted) then
          do m = 1,nbatch
             Kb(m,a1,a3) = Kb(m,a1,a3) + val*Db(m,a2,a4)
             if (n12) Kb(m,a2,a3) = Kb(m,a2,a3) + val*Db(m,a1,a4)
             if (n34) Kb(m,a1,a4) = Kb(m,a1,a4) + val*Db(m,a2,a3)
             if (n12 .and. n34) Kb(m,a2,a4) = Kb(m,a2,a4) + val*Db(m,a1,a3)
             if (.not. sbk) then
                Kb(m,a3,a1) = Kb(m,a3,a1) + val*Db(m,a4,a2)
                if (n34) Kb(m,a4,a1) = Kb(m,a4,a1) + val*Db(m,a3,a2)
                if (n12) Kb(m,a3,a2) = Kb(m,a3,a2) + val*Db(m,a4,a1)
                if (n12 .and. n34) Kb(m,a4,a2) = Kb(m,a4,a2) + val*Db(m,a3,a1)
             endif
          enddo
       endif
    endif
end subroutine accumulate_quartet_jk

end submodule coulomb_impl
