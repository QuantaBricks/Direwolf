! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! Assembles the total analytic energy gradient (force) from 1-electron and 2-electron integral derivatives.

submodule (mod_integrals) force_impl
implicit none
contains

module subroutine integrals_compute_force(nConts, Pa, Pb, dS, dHcore, dJi, dKa, dKb, g2e, gw)
    use omp_lib, only: omp_get_thread_num, omp_get_num_threads
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Pa(nConts,nConts), Pb(nConts,nConts)
    real(8),intent(out) :: dS(nConts,nConts,3), dHcore(nConts,nConts,3)
    real(8),intent(out) :: dJi(nConts,nConts,3), dKa(nConts,nConts,3), dKb(nConts,nConts,3)
    real(8),intent(out),optional :: g2e(:,:,:)
    real(8),intent(in),optional :: gw(2)

    integer :: i,j
    integer :: shls1e(2),shls2e(4)
    integer :: di,dj,dk,dl
    real(8),allocatable :: buf1e(:,:,:),buf1eV(:,:,:),buf1eT(:,:,:)
    integer(8) :: int2e_ip1_opt
    integer,allocatable :: ao_offset(:), shell_dim(:)
    integer :: si_off, num_off
    integer :: ish,jsh,ksh,lsh,pair_ij,pair_kl,a,b,c,d
    integer :: n_pairs_all,flat_ij
    integer(8) :: fstat_visit,fstat_cut_sw,fstat_cut_dn,fstat_call
    real(8) :: force_density_cutoff
    real(8),allocatable :: dmax_shell(:,:)
    logical :: all_distinct
    real(8),allocatable :: buf_i(:,:,:,:,:),buf_j(:,:,:,:,:),buf_k(:,:,:,:,:),buf_l(:,:,:,:,:)
    real(8),allocatable :: dS_local(:,:,:), dHcore_local(:,:,:)
    real(8),allocatable :: dJi_local(:,:,:), dKa_local(:,:,:), dKb_local(:,:,:)
    real(8),allocatable :: buf1eECPg(:,:,:)
    integer :: dims_arr(2)
    logical :: fast, restricted, use123, use_dens
    real(8) :: wJ, wK, acc12(12)
    real(8),allocatable :: gam4(:,:,:,:,:), g_fb(:,:,:)
    integer :: rc4, ir
    integer(8) :: int2e_ip123_opt
    real(8),allocatable :: buf9(:,:,:,:,:)
    integer :: shl4(4)
    real(8),allocatable :: Pt(:,:), g_local(:,:,:)
    integer :: natoms_f

call twoe_ip1_optimizer_engine(int2e_ip1_opt, atm, size(atm,2), bas, nBases, env)
use123 = present(g2e)
block
   character(len=8) :: e123
   call get_environment_variable('ENGINE_FORCE_IP123', e123)
   if (trim(e123) .eq. '0') use123 = .false.
end block
int2e_ip123_opt = 0_8
if (use123) call twoe_ip123_optimizer_engine(int2e_ip123_opt, atm, size(atm,2), bas, nBases, env)
use_dens = use123 .and. present(gw)
wJ = 0; wK = 0
if (use_dens) then
   wJ = gw(1); wK = gw(2)
endif

allocate(ao_offset(0:nBases-1), shell_dim(0:nBases-1))
num_off = 0
do si_off = 0,nBases-1
   ao_offset(si_off) = num_off
   shell_dim(si_off) = cgto_engine(si_off, bas)
   num_off = num_off + shell_dim(si_off)
enddo

dS = 0
dHcore = 0
!$omp parallel private(i,j,shls1e,di,dj,buf1e,buf1eT,buf1eV,buf1eECPg,dims_arr) &
!$omp&   private(dS_local,dHcore_local)
allocate(dS_local(nConts,nConts,3), dHcore_local(nConts,nConts,3))
dS_local = 0
dHcore_local = 0
!$omp do schedule(static,1)   ! see mod_integrals_coulomb.f90's build_coulomb_direct: ordered merge alone is not enough
do i = 0,nBases-1
   do j = 0,nBases-1
      shls1e(1)=i
      shls1e(2)=j
      di = shell_dim(i)
      dj = shell_dim(j)
      allocate (buf1e(di,dj,3))
      allocate (buf1eT(di,dj,3))
      allocate (buf1eV(di,dj,3))
      call ovlp1e_ip_engine(buf1e, shls1e , atm, size(atm,2),bas,nBases,env,0_8)
      call store1edrv(shls1e,di,dj,ao_offset,nBases,buf1e,NorVEC,nConts,dS_local)
      call nuc1e_ip_engine(buf1eV, shls1e , atm_nuc, nAtoms_nuc,bas,nBases,env_nuc,0_8)
      call kin1e_ip_engine(buf1eT, shls1e , atm, size(atm,2),bas,nBases,env,0_8)
      if (necpbas > 0) then
         allocate(buf1eECPg(di,dj,3))
         dims_arr(1) = di
         dims_arr(2) = dj
         call ecp1e_ipnuc_engine(buf1eECPg, dims_arr, shls1e, atm, &
                                  size(atm,2), basECP, nBases+necpbas, envECP, 0_8, 0_8)
         call store1edrv(shls1e,di,dj,ao_offset,nBases,buf1eT+buf1eV+buf1eECPg,NorVEC,nConts,dHcore_local)
         deallocate(buf1eECPg)
      else
         call store1edrv(shls1e,di,dj,ao_offset,nBases,buf1eT+buf1eV,NorVEC,nConts,dHcore_local)
      endif
      deallocate (buf1e)
      deallocate (buf1eT)
      deallocate (buf1eV)
   enddo
enddo
!$omp end do
block
   integer :: merge_tid, merge_nthreads
   merge_nthreads = omp_get_num_threads()
   do merge_tid = 0, merge_nthreads-1
      !$omp barrier
      if (omp_get_thread_num() .eq. merge_tid) then
         dS = dS + dS_local
         dHcore = dHcore + dHcore_local
      endif
   enddo
end block
deallocate(dS_local, dHcore_local)
!$omp end parallel

dJi = 0
dKa = 0
dKb = 0
if (present(g2e)) g2e = 0
fast = present(g2e)
natoms_f = size(atm,2)
allocate(Pt(nConts,nConts))
Pt = Pa + Pb
restricted = all(Pa == Pb)
allocate(dmax_shell(0:nBases-1,0:nBases-1))
call compute_shell_density_bound(nConts, abs(Pa)+abs(Pb), dmax_shell)
fstat_visit = 0; fstat_cut_sw = 0; fstat_cut_dn = 0; fstat_call = 0

force_density_cutoff = 1.0d-9
block
   character(len=32) :: fdcenv
   fdcenv = ""
   call get_environment_variable("ENGINE_FORCE_SCREEN_CUTOFF", fdcenv)
   if (len_trim(fdcenv) .gt. 0) read(fdcenv,*) force_density_cutoff
end block

n_pairs_all = nBases*(nBases+1)/2
!$omp parallel private(flat_ij,ish,jsh,ksh,lsh,pair_ij,pair_kl,shls2e,di,dj,dk,dl) &
!$omp&   private(buf_i,buf_j,buf_k,buf_l,all_distinct,a,b,c,d) &
!$omp&   private(dJi_local,dKa_local,dKb_local,g_local,buf9,shl4,gam4,g_fb,acc12,rc4,ir) &
!$omp&   reduction(+:fstat_visit,fstat_cut_sw,fstat_cut_dn,fstat_call)
if (fast) then
   allocate(g_local(3,natoms_f,3))
   g_local = 0
   if (use_dens) then
      allocate(g_fb(3,natoms_f,3))
      g_fb = 0
   endif
else
   allocate(dJi_local(nConts,nConts,3), dKa_local(nConts,nConts,3), dKb_local(nConts,nConts,3))
   dJi_local = 0
   dKa_local = 0
   dKb_local = 0
endif
!$omp do schedule(static,1)   ! see mod_integrals_coulomb.f90's build_coulomb_direct: ordered merge alone is not enough
do flat_ij = 0,n_pairs_all-1
   pair_ij = flat_ij
   ish = int((sqrt(8.0d0*dble(pair_ij)+1.0d0)-1.0d0)/2.0d0)
   do while (ish*(ish+1)/2 .gt. pair_ij)
      ish = ish - 1
   enddo
   do while ((ish+1)*(ish+2)/2 .le. pair_ij)
      ish = ish + 1
   enddo
   jsh = pair_ij - ish*(ish+1)/2
   do ksh = 0,nBases-1
   do lsh = 0,ksh
      pair_kl = ksh*(ksh+1)/2 + lsh
      if (pair_kl .gt. pair_ij) cycle
      fstat_visit = fstat_visit + 1
      if (schwarz_bound(ish,jsh)*schwarz_bound(ksh,lsh) .lt. SCHWARZ_CUTOFF) then
         fstat_cut_sw = fstat_cut_sw + 1
         cycle
      endif
      if (schwarz_bound(ish,jsh)*schwarz_bound(ksh,lsh) &
          *max(dmax_shell(ish,jsh), dmax_shell(ksh,lsh), dmax_shell(ish,ksh), dmax_shell(ish,lsh), &
               dmax_shell(jsh,ksh), dmax_shell(jsh,lsh)) .lt. force_density_cutoff) then
         fstat_cut_dn = fstat_cut_dn + 1
         cycle
      endif
      fstat_call = fstat_call + 1
      di = shell_dim(ish); dj = shell_dim(jsh); dk = shell_dim(ksh); dl = shell_dim(lsh)

      if (use_dens) then
         shl4 = (/ish,jsh,ksh,lsh/)
         allocate(gam4(di,dj,dk,dl,4))
         call force_role_gamma(gam4(:,:,:,:,1),(/1,2,3,4/),shl4,Pa,Pb,Pt,restricted,wJ,wK, &
                               di,dj,dk,dl,nConts,ao_offset,nBases,NorVEC)
         if (jsh .ne. ish) then
            call force_role_gamma(gam4(:,:,:,:,2),(/2,1,3,4/),shl4,Pa,Pb,Pt,restricted,wJ,wK, &
                                  di,dj,dk,dl,nConts,ao_offset,nBases,NorVEC)
         else
            gam4(:,:,:,:,2) = 0
         endif
         gam4(:,:,:,:,3:4) = 0
         if (pair_kl .ne. pair_ij) then
            call force_role_gamma(gam4(:,:,:,:,3),(/3,4,1,2/),shl4,Pa,Pb,Pt,restricted,wJ,wK, &
                                  di,dj,dk,dl,nConts,ao_offset,nBases,NorVEC)
            if (lsh .ne. ksh) &
               call force_role_gamma(gam4(:,:,:,:,4),(/4,3,1,2/),shl4,Pa,Pb,Pt,restricted,wJ,wK, &
                                     di,dj,dk,dl,nConts,ao_offset,nBases,NorVEC)
         endif
         call twoe_ip123_grad_engine(acc12, gam4, shl4, atm, size(atm,2), bas, nBases, env, int2e_ip123_opt, rc4)
         deallocate(gam4)
         if (rc4 .eq. 0) then
            do ir = 1,4
               g_local(:,bas(1,shl4(ir)+1)+1,1) = g_local(:,bas(1,shl4(ir)+1)+1,1) + acc12(3*ir-2:3*ir)
            enddo
            cycle
         endif
         allocate(buf9(di,dj,dk,dl,9))
         call twoe_ip123_engine(buf9, shl4, atm, size(atm,2), bas, nBases, env, int2e_ip123_opt)
         call force_contract_role(buf9,0,0,(/1,2,3,4/),shl4,g_fb,natoms_f,Pa,Pb,Pt,restricted, &
                                  di,dj,dk,dl,nConts,ao_offset,nBases,NorVEC)
         if (jsh .ne. ish) &
            call force_contract_role(buf9,3,0,(/2,1,3,4/),shl4,g_fb,natoms_f,Pa,Pb,Pt,restricted, &
                                     di,dj,dk,dl,nConts,ao_offset,nBases,NorVEC)
         if (pair_kl .ne. pair_ij) then
            call force_contract_role(buf9,6,0,(/3,4,1,2/),shl4,g_fb,natoms_f,Pa,Pb,Pt,restricted, &
                                     di,dj,dk,dl,nConts,ao_offset,nBases,NorVEC)
            if (lsh .ne. ksh) &
               call force_contract_role(buf9,0,1,(/4,3,1,2/),shl4,g_fb,natoms_f,Pa,Pb,Pt,restricted, &
                                        di,dj,dk,dl,nConts,ao_offset,nBases,NorVEC)
         endif
         deallocate(buf9)
         cycle
      endif

      if (use123) then
         shl4 = (/ish,jsh,ksh,lsh/)
         allocate(buf9(di,dj,dk,dl,9))
         call twoe_ip123_engine(buf9, shl4, atm, size(atm,2), bas, nBases, env, int2e_ip123_opt)
         call force_contract_role(buf9,0,0,(/1,2,3,4/),shl4,g_local,natoms_f,Pa,Pb,Pt,restricted, &
                                  di,dj,dk,dl,nConts,ao_offset,nBases,NorVEC)
         if (jsh .ne. ish) &
            call force_contract_role(buf9,3,0,(/2,1,3,4/),shl4,g_local,natoms_f,Pa,Pb,Pt,restricted, &
                                     di,dj,dk,dl,nConts,ao_offset,nBases,NorVEC)
         if (pair_kl .ne. pair_ij) then
            call force_contract_role(buf9,6,0,(/3,4,1,2/),shl4,g_local,natoms_f,Pa,Pb,Pt,restricted, &
                                     di,dj,dk,dl,nConts,ao_offset,nBases,NorVEC)
            if (lsh .ne. ksh) &
               call force_contract_role(buf9,0,1,(/4,3,1,2/),shl4,g_local,natoms_f,Pa,Pb,Pt,restricted, &
                                        di,dj,dk,dl,nConts,ao_offset,nBases,NorVEC)
         endif
         deallocate(buf9)
         cycle
      endif

      shls2e = (/ish,jsh,ksh,lsh/)
      allocate(buf_i(di,dj,dk,dl,3))
      call twoe_ip1_engine(buf_i, shls2e, atm, size(atm,2),bas,nBases,env,int2e_ip1_opt)
      if (fast) then
         call force_contract_atoms(shls2e,buf_i,g_local,natoms_f,Pa,Pb,Pt,restricted,&
              di,dj,dk,dl,nConts,ao_offset,nBases,NorVEC)
      else
         call store2edrv(shls2e,ao_offset,buf_i,dJi_local,dKa_local,dKb_local,Pa,Pb,di,dj,dk,dl,nConts,nBases,NorVEC)
      endif
      if (jsh .ne. ish) then
         shls2e = (/jsh,ish,ksh,lsh/)
         allocate(buf_j(dj,di,dk,dl,3))
         call twoe_ip1_engine(buf_j, shls2e, atm, size(atm,2),bas,nBases,env,int2e_ip1_opt)
         if (fast) then
            call force_contract_atoms(shls2e,buf_j,g_local,natoms_f,Pa,Pb,Pt,restricted,&
                 dj,di,dk,dl,nConts,ao_offset,nBases,NorVEC)
         else
            call store2edrv(shls2e,ao_offset,buf_j,dJi_local,dKa_local,dKb_local,Pa,Pb,dj,di,dk,dl,nConts,nBases,NorVEC)
         endif
      endif

      if (pair_kl .eq. pair_ij) then
      else
         shls2e = (/ksh,lsh,ish,jsh/)
         allocate(buf_k(dk,dl,di,dj,3))
         call twoe_ip1_engine(buf_k, shls2e, atm, size(atm,2),bas,nBases,env,int2e_ip1_opt)
         if (fast) then
            call force_contract_atoms(shls2e,buf_k,g_local,natoms_f,Pa,Pb,Pt,restricted,&
                 dk,dl,di,dj,nConts,ao_offset,nBases,NorVEC)
         else
            call store2edrv(shls2e,ao_offset,buf_k,dJi_local,dKa_local,dKb_local,Pa,Pb,dk,dl,di,dj,nConts,nBases,NorVEC)
         endif
         if (lsh .eq. ksh) then
         else
            all_distinct = (ish.ne.jsh) .and. (ish.ne.ksh) .and. (ish.ne.lsh) .and. &
                            (jsh.ne.ksh) .and. (jsh.ne.lsh)
            if (all_distinct) then
               allocate(buf_l(dl,dk,di,dj,3))
               do d = 1,dj
                  do c = 1,di
                     do b = 1,dk
                        do a = 1,dl
                           buf_l(a,b,c,d,:) = -( buf_i(c,d,b,a,:) &
                                               + buf_j(d,c,b,a,:) &
                                               + buf_k(b,a,c,d,:) )
                        enddo
                     enddo
                  enddo
               enddo
               shls2e = (/lsh,ksh,ish,jsh/)
               if (fast) then
                  call force_contract_atoms(shls2e,buf_l,g_local,natoms_f,Pa,Pb,Pt,restricted,&
                       dl,dk,di,dj,nConts,ao_offset,nBases,NorVEC)
               else
                  call store2edrv(shls2e,ao_offset,buf_l,dJi_local,dKa_local,dKb_local,Pa,Pb,dl,dk,di,dj,nConts,nBases,NorVEC)
               endif
               deallocate(buf_l)
            else
               shls2e = (/lsh,ksh,ish,jsh/)
               allocate(buf_l(dl,dk,di,dj,3))
               call twoe_ip1_engine(buf_l, shls2e, atm, size(atm,2),bas,nBases,env,int2e_ip1_opt)
               if (fast) then
                  call force_contract_atoms(shls2e,buf_l,g_local,natoms_f,Pa,Pb,Pt,restricted,&
                       dl,dk,di,dj,nConts,ao_offset,nBases,NorVEC)
               else
                  call store2edrv(shls2e,ao_offset,buf_l,dJi_local,dKa_local,dKb_local,Pa,Pb,dl,dk,di,dj,nConts,nBases,NorVEC)
               endif
               deallocate(buf_l)
            endif
         endif
         deallocate(buf_k)
      endif
      if (jsh .ne. ish) deallocate(buf_j)
      deallocate(buf_i)
   enddo
enddo
enddo
!$omp end do
block
   integer :: merge_tid, merge_nthreads
   merge_nthreads = omp_get_num_threads()
   do merge_tid = 0, merge_nthreads-1
      !$omp barrier
      if (omp_get_thread_num() .eq. merge_tid) then
         if (fast) then
            if (use_dens) then
               if (restricted) g_fb(:,:,3) = g_fb(:,:,2)
               g2e(:,:,1) = g2e(:,:,1) + g_local(:,:,1) + wJ*g_fb(:,:,1) + wK*(g_fb(:,:,2) + g_fb(:,:,3))
            else
               g2e(:,:,1:3) = g2e(:,:,1:3) + g_local
            endif
         else
            dJi = dJi + dJi_local
            dKa = dKa + dKa_local
            dKb = dKb + dKb_local
         endif
      endif
   enddo
end block
if (fast) then
   deallocate(g_local)
   if (allocated(g_fb)) deallocate(g_fb)
else
   deallocate(dJi_local, dKa_local, dKb_local)
endif
!$omp end parallel
if (fast .and. restricted .and. .not. use_dens) g2e(:,:,3) = g2e(:,:,2)
block
   character(len=8) :: fstat_env
   integer :: fstat_stat
   call get_environment_variable('ENGINE_JK_STATS', fstat_env, status=fstat_stat)
   if (fstat_stat .eq. 0 .and. trim(fstat_env) .eq. '1') then
      write(6,'(a,i12,a,i12,a,i12,a,i12,a,i12,a,f6.2,a)') &
         ' FSTATS pairs=',n_pairs_all,' visited=',fstat_visit, &
         ' cut_schwarz=',fstat_cut_sw,' cut_density=',fstat_cut_dn, &
         ' calls=',fstat_call,' (',100.0d0*real(fstat_call,8)/max(1.0d0,real(fstat_visit,8)),'% survive)'
      flush(6)
   endif
end block

call cintdel_optimizer(int2e_ip1_opt)
if (int2e_ip123_opt .ne. 0_8) call cintdel_optimizer(int2e_ip123_opt)
deallocate(ao_offset, shell_dim, dmax_shell, Pt)

end subroutine integrals_compute_force

module subroutine integrals_compute_force_exchange_lr(nConts, Pa, Pb, dKa_lr, dKb_lr)
    use mod_exchange, only: RS_omega
    use omp_lib, only: omp_get_thread_num, omp_get_num_threads
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(in) :: Pa(nConts,nConts), Pb(nConts,nConts)
    real(8),intent(out) :: dKa_lr(nConts,nConts,3), dKb_lr(nConts,nConts,3)

    integer :: shls2e(4)
    integer :: di,dj,dk,dl
    integer(8) :: int2e_ip1_opt_lr
    integer,allocatable :: ao_offset(:), shell_dim(:)
    integer :: si_off, num_off
    integer :: ish,jsh,ksh,lsh,pair_ij,pair_kl,a,b,c,d
    integer :: n_pairs_all,flat_ij
    real(8),allocatable :: dmax_shell(:,:)
    logical :: all_distinct
    real(8),allocatable :: buf_i(:,:,:,:,:),buf_j(:,:,:,:,:),buf_k(:,:,:,:,:),buf_l(:,:,:,:,:)
    real(8),allocatable :: dJi_local(:,:,:), dKa_local(:,:,:), dKb_local(:,:,:)

    allocate(ao_offset(0:nBases-1), shell_dim(0:nBases-1))
    num_off = 0
    do si_off = 0,nBases-1
       ao_offset(si_off) = num_off
       shell_dim(si_off) = cgto_engine(si_off, bas)
       num_off = num_off + shell_dim(si_off)
    enddo

    env(9) = RS_omega
    call twoe_ip1_optimizer_engine(int2e_ip1_opt_lr, atm, size(atm,2), bas, nBases, env)

    dKa_lr = 0
    dKb_lr = 0
    allocate(dmax_shell(0:nBases-1,0:nBases-1))
    call compute_shell_density_bound(nConts, abs(Pa)+abs(Pb), dmax_shell)

    n_pairs_all = nBases*(nBases+1)/2
    !$omp parallel private(flat_ij,ish,jsh,ksh,lsh,pair_ij,pair_kl,shls2e,di,dj,dk,dl) &
    !$omp&   private(buf_i,buf_j,buf_k,buf_l,all_distinct,a,b,c,d) &
    !$omp&   private(dJi_local,dKa_local,dKb_local)
    allocate(dJi_local(nConts,nConts,3), dKa_local(nConts,nConts,3), dKb_local(nConts,nConts,3))
    dJi_local = 0
    dKa_local = 0
    dKb_local = 0
    !$omp do schedule(static,1)   ! see mod_integrals_coulomb.f90's build_coulomb_direct: ordered merge alone is not enough
    do flat_ij = 0,n_pairs_all-1
       pair_ij = flat_ij
       ish = int((sqrt(8.0d0*dble(pair_ij)+1.0d0)-1.0d0)/2.0d0)
       do while (ish*(ish+1)/2 .gt. pair_ij)
          ish = ish - 1
       enddo
       do while ((ish+1)*(ish+2)/2 .le. pair_ij)
          ish = ish + 1
       enddo
       jsh = pair_ij - ish*(ish+1)/2
       do ksh = 0,nBases-1
       do lsh = 0,ksh
          pair_kl = ksh*(ksh+1)/2 + lsh
          if (pair_kl .gt. pair_ij) cycle
          if (schwarz_bound(ish,jsh)*schwarz_bound(ksh,lsh) .lt. SCHWARZ_CUTOFF) cycle
          if (schwarz_bound(ish,jsh)*schwarz_bound(ksh,lsh) &
              *max(dmax_shell(ish,jsh), dmax_shell(ksh,lsh), dmax_shell(ish,ksh), dmax_shell(ish,lsh), &
                   dmax_shell(jsh,ksh), dmax_shell(jsh,lsh)) .lt. density_screen_cutoff) cycle
          di = shell_dim(ish); dj = shell_dim(jsh); dk = shell_dim(ksh); dl = shell_dim(lsh)

          shls2e = (/ish,jsh,ksh,lsh/)
          allocate(buf_i(di,dj,dk,dl,3))
          call twoe_ip1_engine(buf_i, shls2e, atm, size(atm,2),bas,nBases,env,int2e_ip1_opt_lr)
          call store2edrv(shls2e,ao_offset,buf_i,dJi_local,dKa_local,dKb_local,Pa,Pb,di,dj,dk,dl,nConts,nBases,NorVEC)

          if (jsh .ne. ish) then
             shls2e = (/jsh,ish,ksh,lsh/)
             allocate(buf_j(dj,di,dk,dl,3))
             call twoe_ip1_engine(buf_j, shls2e, atm, size(atm,2),bas,nBases,env,int2e_ip1_opt_lr)
             call store2edrv(shls2e,ao_offset,buf_j,dJi_local,dKa_local,dKb_local,Pa,Pb,dj,di,dk,dl,nConts,nBases,NorVEC)
          endif

          if (pair_kl .eq. pair_ij) then
          else
             shls2e = (/ksh,lsh,ish,jsh/)
             allocate(buf_k(dk,dl,di,dj,3))
             call twoe_ip1_engine(buf_k, shls2e, atm, size(atm,2),bas,nBases,env,int2e_ip1_opt_lr)
             call store2edrv(shls2e,ao_offset,buf_k,dJi_local,dKa_local,dKb_local,Pa,Pb,dk,dl,di,dj,nConts,nBases,NorVEC)

             if (lsh .eq. ksh) then
             else
                all_distinct = (ish.ne.jsh) .and. (ish.ne.ksh) .and. (ish.ne.lsh) .and. &
                                (jsh.ne.ksh) .and. (jsh.ne.lsh)
                if (all_distinct) then
                   allocate(buf_l(dl,dk,di,dj,3))
                   do d = 1,dj
                      do c = 1,di
                         do b = 1,dk
                            do a = 1,dl
                               buf_l(a,b,c,d,:) = -( buf_i(c,d,b,a,:) &
                                                   + buf_j(d,c,b,a,:) &
                                                   + buf_k(b,a,c,d,:) )
                            enddo
                         enddo
                      enddo
                   enddo
                   shls2e = (/lsh,ksh,ish,jsh/)
                   call store2edrv(shls2e,ao_offset,buf_l,dJi_local,dKa_local,dKb_local,Pa,Pb,dl,dk,di,dj,nConts,nBases,NorVEC)
                   deallocate(buf_l)
                else
                   shls2e = (/lsh,ksh,ish,jsh/)
                   allocate(buf_l(dl,dk,di,dj,3))
                   call twoe_ip1_engine(buf_l, shls2e, atm, size(atm,2),bas,nBases,env,int2e_ip1_opt_lr)
                   call store2edrv(shls2e,ao_offset,buf_l,dJi_local,dKa_local,dKb_local,Pa,Pb,dl,dk,di,dj,nConts,nBases,NorVEC)
                   deallocate(buf_l)
                endif
             endif
             deallocate(buf_k)
          endif
          if (jsh .ne. ish) deallocate(buf_j)
          deallocate(buf_i)
       enddo
    enddo
    enddo
    !$omp end do
    block
       integer :: merge_tid, merge_nthreads
       merge_nthreads = omp_get_num_threads()
       do merge_tid = 0, merge_nthreads-1
          !$omp barrier
          if (omp_get_thread_num() .eq. merge_tid) then
             dKa_lr = dKa_lr + dKa_local
             dKb_lr = dKb_lr + dKb_local
          endif
       enddo
    end block
    deallocate(dJi_local, dKa_local, dKb_local)
    !$omp end parallel

    call cintdel_optimizer(int2e_ip1_opt_lr)
    env(9) = 0.0d0
    deallocate(ao_offset, shell_dim, dmax_shell)

end subroutine integrals_compute_force_exchange_lr

module subroutine integrals_compute_force_1e(nConts, dS, dHcore)
    implicit none
    integer,intent(in) :: nConts
    real(8),intent(out) :: dS(nConts,nConts,3), dHcore(nConts,nConts,3)

    integer :: i,j
    integer :: shls1e(2)
    integer :: di,dj
    real(8),allocatable :: buf1e(:,:,:),buf1eV(:,:,:),buf1eT(:,:,:)
    integer,allocatable :: ao_offset(:), shell_dim(:)
    integer :: si_off, num_off
    real(8),allocatable :: buf1eECPg(:,:,:)
    integer :: dims_arr(2)

    allocate(ao_offset(0:nBases-1), shell_dim(0:nBases-1))
    num_off = 0
    do si_off = 0,nBases-1
       ao_offset(si_off) = num_off
       shell_dim(si_off) = cgto_engine(si_off, bas)
       num_off = num_off + shell_dim(si_off)
    enddo

    dS = 0
    dHcore = 0
    !$omp parallel private(i,j,shls1e,di,dj,buf1e,buf1eT,buf1eV,buf1eECPg,dims_arr)
    !$omp do schedule(static,1)   ! see mod_integrals_coulomb.f90's build_coulomb_direct: ordered merge alone is not enough
    do i = 0,nBases-1
       do j = 0,nBases-1
          shls1e(1)=i
          shls1e(2)=j
          di = shell_dim(i)
          dj = shell_dim(j)
          allocate (buf1e(di,dj,3))
          allocate (buf1eT(di,dj,3))
          allocate (buf1eV(di,dj,3))
          call ovlp1e_ip_engine(buf1e, shls1e , atm, size(atm,2),bas,nBases,env,0_8)
          call store1edrv(shls1e,di,dj,ao_offset,nBases,buf1e,NorVEC,nConts,dS)
          call nuc1e_ip_engine(buf1eV, shls1e , atm_nuc, nAtoms_nuc,bas,nBases,env_nuc,0_8)
          call kin1e_ip_engine(buf1eT, shls1e , atm, size(atm,2),bas,nBases,env,0_8)
          if (necpbas > 0) then
             allocate(buf1eECPg(di,dj,3))
             dims_arr(1) = di
             dims_arr(2) = dj
             call ecp1e_ipnuc_engine(buf1eECPg, dims_arr, shls1e, atm, &
                                      size(atm,2), basECP, nBases+necpbas, envECP, 0_8, 0_8)
             call store1edrv(shls1e,di,dj,ao_offset,nBases,buf1eT+buf1eV+buf1eECPg,NorVEC,nConts,dHcore)
             deallocate(buf1eECPg)
          else
             call store1edrv(shls1e,di,dj,ao_offset,nBases,buf1eT+buf1eV,NorVEC,nConts,dHcore)
          endif
          deallocate (buf1e)
          deallocate (buf1eT)
          deallocate (buf1eV)
       enddo
    enddo
    !$omp end do
    !$omp end parallel

    deallocate(ao_offset, shell_dim)

end subroutine integrals_compute_force_1e

module subroutine integrals_nuc_attraction_deriv(coor_bohr, nConts, Dr)
    implicit none
    real(8),intent(in) :: coor_bohr(3)
    integer,intent(in) :: nConts
    real(8),intent(out) :: Dr(nConts,nConts,3)

    integer :: i2,j2,di,dj
    integer :: shls1e(2)
    real(8),allocatable :: buf1e(:,:,:)
    integer,allocatable :: ao_offset(:), shell_dim(:)
    integer :: si_off, num_off

    env(5) = coor_bohr(1)
    env(6) = coor_bohr(2)
    env(7) = coor_bohr(3)

    allocate(ao_offset(0:nBases-1), shell_dim(0:nBases-1))
    num_off = 0
    do si_off = 0,nBases-1
       ao_offset(si_off) = num_off
       shell_dim(si_off) = cgto_engine(si_off, bas)
       num_off = num_off + shell_dim(si_off)
    enddo

    Dr = 0.0d0

    !$omp parallel do private(i2,j2,shls1e,di,dj,buf1e) schedule(dynamic)
    do i2 = 0,nBases-1
      do j2 = 0,nBases-1
       if (schwarz_bound(i2,j2) .lt. SCHWARZ_CUTOFF) cycle
       shls1e(1)=i2
       shls1e(2)=j2
       di = shell_dim(i2)
       dj = shell_dim(j2)
       allocate (buf1e(di,dj,3))
       call rinv1e_ip_engine(buf1e, shls1e , atm, size(atm,2),bas,nBases,env,0_8)
       call store1edrv(shls1e,di,dj,ao_offset,nBases,buf1e,NorVEC,nConts,Dr)
       deallocate(buf1e)
      enddo
    enddo
    !$omp end parallel do
    deallocate(ao_offset, shell_dim)

end subroutine integrals_nuc_attraction_deriv

module subroutine integrals_nuc_deriv_allatoms(nConts, natoms_in, Ptot, force_out)
use MOL_info, only: atoms, nAtoms
implicit none
INCLUDE 'parameter.h'
integer,intent(in) :: nConts, natoms_in
real(8),intent(in) :: Ptot(nConts,nConts)
real(8),intent(out) :: force_out(natoms_in,3)

integer :: i2,j2,di,dj,i,j,k,a
integer :: shls1e(4)
integer :: si_off, num_off, off_grids, maxd
real(8) :: w
real(8),allocatable :: buf(:), env_g(:)
integer,allocatable :: ao_offset(:), shell_dim(:)

allocate(env_g(size(env) + 3*natoms_in))
env_g = 0.0d0
env_g(1:size(env)) = env(1:size(env))
off_grids = size(env)
do a = 1,natoms_in
   env_g(off_grids + 3*(a-1) + 1) = atoms(a)%coor(1)*ans2bohr
   env_g(off_grids + 3*(a-1) + 2) = atoms(a)%coor(2)*ans2bohr
   env_g(off_grids + 3*(a-1) + 3) = atoms(a)%coor(3)*ans2bohr
enddo
env_g(12) = dble(natoms_in)
env_g(13) = dble(off_grids)

allocate(ao_offset(0:nBases-1), shell_dim(0:nBases-1))
num_off = 0
maxd = 0
do si_off = 0,nBases-1
   ao_offset(si_off) = num_off
   shell_dim(si_off) = cgto_engine(si_off, bas)
   num_off = num_off + shell_dim(si_off)
   maxd = max(maxd, shell_dim(si_off))
enddo

force_out = 0.0d0

!$omp parallel private(i2,j2,di,dj,i,j,k,a,shls1e,w,buf) &
!$omp&   reduction(+:force_out)
allocate(buf(natoms_in*maxd*maxd*3))
!$omp do schedule(dynamic)
do i2 = 0,nBases-1
  do j2 = 0,nBases-1
   if (schwarz_bound(i2,j2) .lt. SCHWARZ_CUTOFF) cycle
   di = shell_dim(i2)
   dj = shell_dim(j2)
   shls1e(1) = i2
   shls1e(2) = j2
   shls1e(3) = 0
   shls1e(4) = natoms_in
   call grids1e_ip_engine(buf, shls1e, atm, size(atm,2), bas, nBases, env_g, 0_8)
   do k = 1,3
      do j = 1,dj
         do i = 1,di
            w = Ptot(ao_offset(i2)+i, ao_offset(j2)+j) &
                * NorVEC(ao_offset(i2)+i) * NorVEC(ao_offset(j2)+j)
            if (w .eq. 0.0d0) cycle
            do a = 1,natoms_in
               force_out(a,k) = force_out(a,k) + w * &
                  buf(a + natoms_in*((i-1) + di*((j-1) + dj*(k-1))))
            enddo
         enddo
      enddo
   enddo
  enddo
enddo
!$omp end do
deallocate(buf)
!$omp end parallel

deallocate(ao_offset, shell_dim, env_g)

end subroutine integrals_nuc_deriv_allatoms

module subroutine integrals_ecp_force(nConts_in, natoms_in, Ptot, ecpForce)
use MOL_info
    implicit none
INCLUDE 'parameter.h'
    integer,intent(in) :: nConts_in, natoms_in
    real(8),intent(in) :: Ptot(nConts_in,nConts_in)
    real(8),intent(out) :: ecpForce(natoms_in,3)

    integer :: i,j,iatm,ia
    integer :: shls1e(2)
    integer :: di,dj
    integer :: dims_arr(2)
    real(8),allocatable :: buf1e(:,:,:)
    integer,allocatable :: ao_offset(:), shell_dim(:)
    integer :: si_off, num_off
    logical,allocatable :: atom_has_ecp(:)
    real(8),allocatable :: Dr_local(:,:,:), Dr(:,:,:)
    real(8),parameter :: ECP_SKIP_R2 = 144.0d0
    real(8) :: r_iatm(3), r_i(3), r_j(3)
    integer :: iatm_of_i, iatm_of_j

    ecpForce = 0.0d0
    if (necpbas .le. 0) return

    allocate(atom_has_ecp(natoms_in))
    atom_has_ecp = .false.
    do i = nBases+1, nBases+necpbas
       ia = basECP(1,i) + 1
       atom_has_ecp(ia) = .true.
    enddo

    allocate(ao_offset(0:nBases-1), shell_dim(0:nBases-1))
    num_off = 0
    do si_off = 0,nBases-1
       ao_offset(si_off) = num_off
       shell_dim(si_off) = cgto_engine(si_off, bas)
       num_off = num_off + shell_dim(si_off)
    enddo

    allocate(Dr(nConts_in,nConts_in,3))
    do iatm = 1,natoms_in
       if (.not. atom_has_ecp(iatm)) cycle
       envECP(18) = dble(iatm-1)
       r_iatm = atoms(iatm)%coor*ans2bohr
       Dr = 0.0d0
       !$omp parallel private(i,j,shls1e,di,dj,buf1e,dims_arr) private(Dr_local) &
       !$omp&   private(r_i,r_j,iatm_of_i,iatm_of_j)
       allocate(Dr_local(nConts_in,nConts_in,3))
       Dr_local = 0.0d0
       !$omp do schedule(dynamic)
       do i = 0,nBases-1
          do j = 0,nBases-1
             shls1e(1) = i
             shls1e(2) = j
             di = shell_dim(i)
             dj = shell_dim(j)
             allocate(buf1e(di,dj,3))
             iatm_of_i = bas(1,i+1) + 1
             iatm_of_j = bas(1,j+1) + 1
             r_i = atoms(iatm_of_i)%coor*ans2bohr
             r_j = atoms(iatm_of_j)%coor*ans2bohr
             if (sum((r_i-r_iatm)**2) .gt. ECP_SKIP_R2 .and. &
                 sum((r_j-r_iatm)**2) .gt. ECP_SKIP_R2) then
                buf1e = 0.0d0
             else
                dims_arr(1) = di
                dims_arr(2) = dj
                call ecp1e_iprinv_engine(buf1e, dims_arr, shls1e, atm, &
                                          size(atm,2), basECP, nBases+necpbas, envECP, 0_8, 0_8)
             endif
             call store1edrv(shls1e,di,dj,ao_offset,nBases,buf1e,NorVEC,nConts_in,Dr_local)
             deallocate(buf1e)
          enddo
       enddo
       !$omp end do
       !$omp critical
       Dr = Dr + Dr_local
       !$omp end critical
       deallocate(Dr_local)
       !$omp end parallel

       do i = 1,nConts_in
          do j = 1,nConts_in
             ecpForce(iatm,:) = ecpForce(iatm,:) + 2.0d0*Ptot(i,j)*Dr(i,j,:)
          enddo
       enddo
    enddo
    deallocate(Dr, ao_offset, shell_dim, atom_has_ecp)

end subroutine integrals_ecp_force

subroutine force_contract_atoms(shls,buf2e,g,nat,Pa,Pb,Pt,restricted,di,dj,dk,dl,nConts,ao_offset,nBases,Norfac)
    implicit none
    integer,intent(in) :: shls(4),di,dj,dk,dl,nat,nConts,nBases
    integer,intent(in) :: ao_offset(0:nBases-1)
    real(8),intent(in) :: buf2e(di,dj,dk,dl,3)
    real(8),intent(inout) :: g(3,nat,3)
    real(8),intent(in) :: Pa(nConts,nConts),Pb(nConts,nConts),Pt(nConts,nConts),Norfac(nConts)
    logical,intent(in) :: restricted
    integer :: is,js,ks,ls,i,j,k,l,e1,e2,e3,e4,c,iat
    logical :: kd
    real(8) :: wj,cj,cka,ckb,nr,x,acc(3,3)

    is = ao_offset(shls(1)); js = ao_offset(shls(2))
    ks = ao_offset(shls(3)); ls = ao_offset(shls(4))
    kd = (shls(3) .ne. shls(4))
    wj = merge(2.0d0, 1.0d0, kd)
    iat = bas(1,shls(1)+1) + 1
    acc = 0
    do l = 1,dl
       e4 = ls+l
       do k = 1,dk
          e3 = ks+k
          do j = 1,dj
             e2 = js+j
             do i = 1,di
                e1 = is+i
                nr = Norfac(e1)*Norfac(e2)*Norfac(e3)*Norfac(e4)
                cj = wj*Pt(e1,e2)*Pt(e3,e4)*nr
                cka = Pa(e1,e3)*Pa(e2,e4)
                if (kd) cka = cka + Pa(e1,e4)*Pa(e2,e3)
                cka = cka*nr
                do c = 1,3
                   x = buf2e(i,j,k,l,c)
                   acc(c,1) = acc(c,1) + x*cj
                   acc(c,2) = acc(c,2) + x*cka
                enddo
                if (.not. restricted) then
                   ckb = Pb(e1,e3)*Pb(e2,e4)
                   if (kd) ckb = ckb + Pb(e1,e4)*Pb(e2,e3)
                   ckb = ckb*nr
                   do c = 1,3
                      acc(c,3) = acc(c,3) + buf2e(i,j,k,l,c)*ckb
                   enddo
                endif
             enddo
          enddo
       enddo
    enddo
    g(:,iat,:) = g(:,iat,:) + acc
end subroutine force_contract_atoms

subroutine force_contract_role(buf9,c0,dsum,pp,shl,g,nat,Pa,Pb,Pt,restricted,di,dj,dk,dl,nConts,ao_offset,nBases,Norfac)
    implicit none
    integer,intent(in) :: c0,dsum,pp(4),shl(4),nat,di,dj,dk,dl,nConts,nBases
    integer,intent(in) :: ao_offset(0:nBases-1)
    real(8),intent(in) :: buf9(di,dj,dk,dl,9)
    real(8),intent(inout) :: g(3,nat,3)
    real(8),intent(in) :: Pa(nConts,nConts),Pb(nConts,nConts),Pt(nConts,nConts),Norfac(nConts)
    logical,intent(in) :: restricted
    integer :: off(4),n(4),e(4),a,b,c,d,cc,iat,E1,E2,E3,E4
    logical :: kd
    real(8) :: wj,cj,cka,ckb,nr,x(3),acc(3,3)

    off = (/ao_offset(shl(1)),ao_offset(shl(2)),ao_offset(shl(3)),ao_offset(shl(4))/)
    n = (/di,dj,dk,dl/)
    kd = (shl(pp(3)) .ne. shl(pp(4)))
    wj = merge(2.0d0, 1.0d0, kd)
    iat = bas(1,shl(pp(1))+1) + 1
    acc = 0
    do d = 1,dl
       e(4) = off(4)+d
       do c = 1,dk
          e(3) = off(3)+c
          do b = 1,dj
             e(2) = off(2)+b
             do a = 1,di
                e(1) = off(1)+a
                E1 = e(pp(1)); E2 = e(pp(2)); E3 = e(pp(3)); E4 = e(pp(4))
                nr = Norfac(E1)*Norfac(E2)*Norfac(E3)*Norfac(E4)
                cj = wj*Pt(E1,E2)*Pt(E3,E4)*nr
                cka = Pa(E1,E3)*Pa(E2,E4)
                if (kd) cka = cka + Pa(E1,E4)*Pa(E2,E3)
                cka = cka*nr
                if (dsum .eq. 0) then
                   do cc = 1,3
                      x(cc) = buf9(a,b,c,d,c0+cc)
                   enddo
                else
                   do cc = 1,3
                      x(cc) = -(buf9(a,b,c,d,cc)+buf9(a,b,c,d,3+cc)+buf9(a,b,c,d,6+cc))
                   enddo
                endif
                acc(:,1) = acc(:,1) + x*cj
                acc(:,2) = acc(:,2) + x*cka
                if (.not. restricted) then
                   ckb = Pb(E1,E3)*Pb(E2,E4)
                   if (kd) ckb = ckb + Pb(E1,E4)*Pb(E2,E3)
                   acc(:,3) = acc(:,3) + x*(ckb*nr)
                endif
             enddo
          enddo
       enddo
    enddo
    g(:,iat,:) = g(:,iat,:) + acc
end subroutine force_contract_role

subroutine force_role_gamma(gam,pp,shl,Pa,Pb,Pt,restricted,wJ,wK,di,dj,dk,dl,nConts,ao_offset,nBases,Norfac)
    implicit none
    integer,intent(in) :: pp(4),shl(4),di,dj,dk,dl,nConts,nBases
    integer,intent(in) :: ao_offset(0:nBases-1)
    real(8),intent(out) :: gam(di,dj,dk,dl)
    real(8),intent(in) :: Pa(nConts,nConts),Pb(nConts,nConts),Pt(nConts,nConts),Norfac(nConts)
    logical,intent(in) :: restricted
    real(8),intent(in) :: wJ,wK
    integer :: off(4),e(4),a,b,c,d,E1,E2,E3,E4
    logical :: kd
    real(8) :: wj2,cj,cka,ckb,nr

    off = (/ao_offset(shl(1)),ao_offset(shl(2)),ao_offset(shl(3)),ao_offset(shl(4))/)
    kd = (shl(pp(3)) .ne. shl(pp(4)))
    wj2 = merge(2.0d0, 1.0d0, kd)
    do d = 1,dl
       e(4) = off(4)+d
       do c = 1,dk
          e(3) = off(3)+c
          do b = 1,dj
             e(2) = off(2)+b
             do a = 1,di
                e(1) = off(1)+a
                E1 = e(pp(1)); E2 = e(pp(2)); E3 = e(pp(3)); E4 = e(pp(4))
                nr = Norfac(E1)*Norfac(E2)*Norfac(E3)*Norfac(E4)
                cj = wj2*Pt(E1,E2)*Pt(E3,E4)
                cka = Pa(E1,E3)*Pa(E2,E4)
                if (kd) cka = cka + Pa(E1,E4)*Pa(E2,E3)
                if (restricted) then
                   ckb = cka
                else
                   ckb = Pb(E1,E3)*Pb(E2,E4)
                   if (kd) ckb = ckb + Pb(E1,E4)*Pb(E2,E3)
                endif
                gam(a,b,c,d) = nr*(wJ*cj + wK*(cka + ckb))
             enddo
          enddo
       enddo
    enddo
end subroutine force_role_gamma

end submodule force_impl
