! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! Builds the DFT quadrature grid (Becke partitioning, radial/angular point generation, including NLC/VV10 variants).

subroutine load_or_generate_grid(info)
use MOL_info
use GRID_info
implicit none
integer :: info
character(len=512) :: gpath
logical :: ok
call get_environment_variable("ENGINE_XC_GRID_FILE", gpath)
if (len_trim(gpath) > 0) then
   call gridgen_from_file(trim(gpath), ok)
   if (ok) return
   print '(A)', " [GRIDFILE] could not read "//trim(gpath)//" - generating instead"
endif
call gridgen(info)
end subroutine load_or_generate_grid

subroutine gridgen_from_file(path, ok)
use MOL_info
use GRID_info
implicit none
character(len=*), intent(in) :: path
logical, intent(out) :: ok
integer :: u, ios, n, k
real(8) :: gx, gy, gz, gw
ok = .false.
open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
if (ios /= 0) return
n = 0
do
   read(u, *, iostat=ios) gx, gy, gz, gw
   if (ios /= 0) exit
   n = n + 1
enddo
if (n <= 0) then
   close(u)
   return
endif
rewind(u)
if (allocated(Grids)) deallocate(Grids)
allocate(Grids(n))
do k = 1, n
   read(u, *, iostat=ios) gx, gy, gz, gw
   if (ios /= 0) exit
   Grids(k)%coor(1) = gx
   Grids(k)%coor(2) = gy
   Grids(k)%coor(3) = gz
   Grids(k)%weight  = gw
enddo
close(u)
call spatial_sort_grid(n)
ngrids = n
print '(A,I0,A)', " [GRIDFILE] loaded ", n, " points from "//trim(path)
ok = .true.
end subroutine gridgen_from_file

subroutine gridgen(info)
use MOL_info
use GRID_info
use omp_lib, only: omp_get_wtime
    implicit none
INCLUDE 'parameter.h'
    interface
       subroutine gridgen_count_points(totGrid, grdRec)
       integer,intent(out) :: totGrid
       integer,allocatable,intent(out) :: grdRec(:,:)
       end subroutine gridgen_count_points
    end interface
    integer    :: i,j,k,label,info,Ntemp
    integer    :: ii,jj,kk
    integer    :: iatm
    integer    :: totGrid,radpot,sphpot
    integer    :: nr_quarter,cursphpot,row
    integer    :: acap
    integer,allocatable    :: grdRec(:,:)
    real(8),allocatable    :: potx(:),poty(:),potz(:),potw(:)
    real(8)    :: radx,radr,radw,d_min,ratio
    real(8)    :: parm
    real(8)    :: radr_pre,radw_pre
    real(8)    :: rmiu,tmps,sij
    integer    :: n_pairs,ip
    integer,allocatable :: pair_i(:),pair_j(:)
    integer,allocatable :: far_j_list(:), far_j_start(:), far_j_count(:)
    integer :: n_far, far_ii, far_jj
    real(8) :: PAIR_CUTOFF = 30.0d0
    character(len=32) :: pcenv
    real(8) :: pcval
    integer :: pcios
    real(8),allocatable    :: Rij(:,:),aij_mat(:,:),Rinv(:,:),Aat_b(:,:)
    integer,allocatable    :: adj_start(:), adj_list(:)
    real(8),allocatable    :: rdist(:)
    logical :: becke_pairs
    logical,parameter :: BECKE_PRUNED = .false.
    character(len=8) :: bpenv
    real(8) :: bfrac
    real(8)    :: chi,uij,aij

    real(8),allocatable    :: Pvec(:)
    integer,allocatable    :: atom_offset(:)
    integer :: atom_npts
    real(8) :: tg0, tg1, tg2, tg3, tgb0, tgb1, tgb2
    logical :: becke_dev
    integer,allocatable :: pt_atom(:)

call get_environment_variable("ENGINE_XC_PAIR_CUTOFF", pcenv)
if (len_trim(pcenv) > 0) then
   read(pcenv, *, iostat=pcios) pcval
   if (pcios == 0 .and. pcval > 0.0d0) PAIR_CUTOFF = pcval
endif
becke_pairs = .false.
call get_environment_variable("ENGINE_XC_BECKE_PAIRS", bpenv)
if (len_trim(bpenv) > 0 .and. trim(bpenv) /= '0') becke_pairs = .true.

   tg0 = omp_get_wtime()
   call gridgen_count_points(totGrid, grdRec)
   if (.not. engine_quiet) print '(A,I0)',"  VXC grid points: ",totGrid
   call flush(6)
   nGrids = totGrid
   tg1 = omp_get_wtime()
   if (allocated(Grids)) deallocate(Grids)
   allocate(Grids(totGrid))
   allocate(Rij(natoms,natoms))
   allocate(aij_mat(natoms,natoms))
   Rij = 0
   aij_mat = 0
   do ii = 1,natoms
      do jj = 1,natoms
         if (ii .eq. jj) cycle
         Rij(ii,jj) = dsqrt(sum((atoms(ii)%coor*ans2bohr - atoms(jj)%coor*ans2bohr)**2))
         if (xcgrid_use_treutler_aij) then
            chi = dsqrt(covrad(atoms(ii)%charge))/dsqrt(covrad(atoms(jj)%charge))
         else
            chi = covrad(atoms(ii)%charge)/covrad(atoms(jj)%charge)
         endif
         uij = (chi-1)/(chi+1)
         aij = uij/(uij**2 -1)
         if (aij >  0.5)  aij = 0.5
         if (aij < -0.5)  aij = -0.5
         aij_mat(ii,jj) = aij
      enddo
   enddo
   allocate(Rinv(natoms,natoms), Aat_b(3,natoms))
   Rinv = 0
   do ii = 1,natoms
      do jj = 1,natoms
         if (ii .ne. jj) Rinv(ii,jj) = 1.0d0/Rij(ii,jj)
      enddo
      Aat_b(:,ii) = atoms(ii)%coor*ans2bohr
   enddo
   n_pairs = 0
   do ii = 1,natoms-1
      do jj = ii+1,natoms
         if (Rij(ii,jj) .lt. PAIR_CUTOFF) n_pairs = n_pairs + 1
      enddo
   enddo
   allocate(pair_i(n_pairs),pair_j(n_pairs))
   n_pairs = 0
   do ii = 1,natoms-1
      do jj = ii+1,natoms
         if (Rij(ii,jj) .lt. PAIR_CUTOFF) then
            n_pairs = n_pairs + 1
            pair_i(n_pairs) = ii
            pair_j(n_pairs) = jj
         endif
      enddo
   enddo
   allocate(far_j_start(natoms), far_j_count(natoms))
   n_far = 0
   do far_ii = 1,natoms
      far_j_start(far_ii) = n_far+1
      do far_jj = 1,natoms
         if (far_jj .eq. far_ii) cycle
         if (Rij(far_ii,far_jj) .ge. PAIR_CUTOFF) n_far = n_far+1
      enddo
      far_j_count(far_ii) = n_far - far_j_start(far_ii) + 1
   enddo
   allocate(adj_start(natoms+1), adj_list(max(1, 2*n_pairs)))
   adj_start = 0
   do ip = 1,n_pairs
      adj_start(pair_i(ip)) = adj_start(pair_i(ip)) + 1
      adj_start(pair_j(ip)) = adj_start(pair_j(ip)) + 1
   enddo
   block
      integer :: fill(natoms), nadj, cnt
      nadj = 1
      do far_ii = 1,natoms
         cnt = adj_start(far_ii)
         adj_start(far_ii) = nadj
         nadj = nadj + cnt
      enddo
      adj_start(natoms+1) = nadj
      fill = adj_start(1:natoms)
      do ip = 1,n_pairs
         adj_list(fill(pair_i(ip))) = pair_j(ip) ; fill(pair_i(ip)) = fill(pair_i(ip)) + 1
         adj_list(fill(pair_j(ip))) = pair_i(ip) ; fill(pair_j(ip)) = fill(pair_j(ip)) + 1
      enddo
   end block
   allocate(far_j_list(n_far))
   n_far = 0
   do far_ii = 1,natoms
      do far_jj = 1,natoms
         if (far_jj .eq. far_ii) cycle
         if (Rij(far_ii,far_jj) .ge. PAIR_CUTOFF) then
            n_far = n_far+1
            far_j_list(n_far) = far_jj
         endif
      enddo
   enddo
   allocate(atom_offset(natoms))
   atom_npts = 0
   do iatm = 1,natoms
      atom_offset(iatm) = atom_npts
      select case (int(atoms(iatm)%charge))
      case (:2);   row = 1
      case (3:10); row = 2
      case default; row = 3
      end select
      acap = xcgrid_ang_cap(atoms(iatm)%npShell, atoms(iatm)%ndShell, &
                            atoms(iatm)%nfShell, atoms(iatm)%ngShell)
      if (force_dense) acap = 100000
      do i = 1,grdRec(iatm,1)
         call xcgrid_m3_radial(int(atoms(iatm)%charge), i, grdRec(iatm,1), radr_pre, radw_pre)
         ratio = radr_pre / (covrad(atoms(iatm)%charge)*ans2bohr)
         d_min = 0.0d0
         if (xcgrid_use_dmin_table .and. natoms .gt. 1) &
            call xcgrid_dmin_shell(radr_pre, Rij(iatm,:), iatm, natoms, d_min)
         atom_npts = atom_npts + xcgrid_atom_sphpot(grdRec(iatm,2), xcgrid_theory_anggrid(row), &
                        ratio, row, int(atoms(iatm)%charge), acap, &
                        xcgrid_use_dmin_table .and. natoms .gt. 1, d_min)
      enddo
   enddo

   becke_dev = .false.
   if (becke_dev) allocate(pt_atom(totGrid))
   !$omp parallel &
   !$omp&   private(iatm,radpot,sphpot,nr_quarter,cursphpot,row,ratio,d_min) &
   !$omp&   private(parm,i,j,radx,radr,radw,Ntemp,potx,poty,potz,potw) &
   !$omp&   private(label,ii,jj,ip,rdist,Pvec,rmiu,tmps,sij,far_jj,bfrac)
   allocate(potx(1202),poty(1202),potz(1202),potw(1202))
   allocate(Pvec(natoms))
   allocate(rdist(natoms))
   !$omp do schedule(dynamic)
   do iatm = 1,natoms
      radpot = grdRec(iatm,1)
      sphpot = grdRec(iatm,2)
      label = atom_offset(iatm) + 1
      select case (int(atoms(iatm)%charge))
      case (:2);   row = 1
      case (3:10); row = 2
      case default; row = 3
      end select
      acap = xcgrid_ang_cap(atoms(iatm)%npShell, atoms(iatm)%ndShell, &
                            atoms(iatm)%nfShell, atoms(iatm)%ngShell)
      if (force_dense) acap = 100000
      do i = 1,radpot
         call xcgrid_m3_radial(int(atoms(iatm)%charge), i, radpot, radr, radw)
         ratio = radr / (covrad(atoms(iatm)%charge)*ans2bohr)
         d_min = 0.0d0
         if (xcgrid_use_dmin_table .and. natoms .gt. 1) &
            call xcgrid_dmin_shell(radr, Rij(iatm,:), iatm, natoms, d_min)
         cursphpot = xcgrid_atom_sphpot(sphpot, xcgrid_theory_anggrid(row), &
                        ratio, row, int(atoms(iatm)%charge), acap, &
                        xcgrid_use_dmin_table .and. natoms .gt. 1, d_min)
         if (xcgrid_dump_shells) then
            !$omp critical
            print '(A,I4,A,I4,A,I5,A,F12.6,A,ES12.4,A,I5)', &
               " [SHELL] atom=", iatm, " Z=", int(atoms(iatm)%charge), &
               " i=", i, " r=", radr, " w=", radw, " ang=", cursphpot
            !$omp end critical
         endif
         select case (cursphpot)
         case (974); call LD0974(potx,poty,potz,potw,Ntemp)
         case (770); call LD0770(potx,poty,potz,potw,Ntemp)
         case (590); call LD0590(potx,poty,potz,potw,Ntemp)
         case (434); call LD0434(potx,poty,potz,potw,Ntemp)
         case (350); call LD0350(potx,poty,potz,potw,Ntemp)
         case (302); call LD0302(potx,poty,potz,potw,Ntemp)
         case (266); call LD0266(potx,poty,potz,potw,Ntemp)
         case (230); call LD0230(potx,poty,potz,potw,Ntemp)
         case (194); call LD0194(potx,poty,potz,potw,Ntemp)
         case (170); call LD0170(potx,poty,potz,potw,Ntemp)
         case (146); call LD0146(potx,poty,potz,potw,Ntemp)
         case (110); call LD0110(potx,poty,potz,potw,Ntemp)
         case (86);  call LD0086(potx,poty,potz,potw,Ntemp)
         case (74);  call LD0074(potx,poty,potz,potw,Ntemp)
         case (50);  call LD0050(potx,poty,potz,potw,Ntemp)
         case (38);  call LD0038(potx,poty,potz,potw,Ntemp)
         case (26);  call LD0026(potx,poty,potz,potw,Ntemp)
         case (14);  call LD0014(potx,poty,potz,potw,Ntemp)
         case (6);   call LD0006(potx,poty,potz,potw,Ntemp)
         case default
            write(*,'(A,I0,A)') " grid_gen: no Lebedev grid for order ", &
                 cursphpot, " - aborting (pruning emitted an unsupported order)"
            stop 1
         end select
         do j = 1,Ntemp
            Grids(label)%coor(1)=radr*potx(j) + atoms(iatm)%coor(1)*ans2bohr
            Grids(label)%coor(2)=radr*poty(j) + atoms(iatm)%coor(2)*ans2bohr
            Grids(label)%coor(3)=radr*potz(j) + atoms(iatm)%coor(3)*ans2bohr
            Grids(label)%owner = iatm
            if (becke_dev) then
               Grids(label)%weight = radw*potw(j)
               pt_atom(label) = iatm
               label = 1 + label
               cycle
            endif
            do ii = 1,natoms
               rdist(ii) = dsqrt(sum((Grids(label)%coor - atoms(ii)%coor*ans2bohr)**2))
            enddo
            if (.not. becke_pairs) then
               call becke_point_fraction(natoms, rdist, Rij, Rinv, aij_mat, iatm, adj_start, adj_list, far_j_start, &
                                         far_j_count, far_j_list, PAIR_CUTOFF, bfrac)
               Grids(label)%weight = radw*potw(j)*bfrac
               label = 1 + label
               cycle
            endif
            Pvec = 1.0D0
            do ip = 1,n_pairs
               ii = pair_i(ip)
               jj = pair_j(ip)
               rmiu = (rdist(ii)-rdist(jj))/Rij(ii,jj)
               rmiu = rmiu + aij_mat(ii,jj)*(1-rmiu**2)

               tmps = 1.5D0 *(rmiu) - 0.5D0*(rmiu)**3
               tmps = 1.5D0 *(tmps) - 0.5D0*(tmps)**3
               tmps = 1.5D0 *(tmps) - 0.5D0*(tmps)**3
               sij = 0.5D0 * (1-tmps)
               Pvec(ii) = Pvec(ii) * sij
               Pvec(jj) = Pvec(jj) * (1.0D0 - sij)
            enddo
            do ip = far_j_start(iatm),far_j_start(iatm)+far_j_count(iatm)-1
               far_jj = far_j_list(ip)
               rmiu = (rdist(iatm)-rdist(far_jj))/Rij(iatm,far_jj)
               rmiu = rmiu + aij_mat(iatm,far_jj)*(1-rmiu**2)

               tmps = 1.5D0 *(rmiu) - 0.5D0*(rmiu)**3
               tmps = 1.5D0 *(tmps) - 0.5D0*(tmps)**3
               tmps = 1.5D0 *(tmps) - 0.5D0*(tmps)**3
               sij = 0.5D0 * (1-tmps)
               Pvec(iatm) = Pvec(iatm) * sij
               Pvec(far_jj) = Pvec(far_jj) * (1.0D0 - sij)
            enddo
            Grids(label)%weight =radw*potw(j)*Pvec(iatm)/sum(Pvec)
            label = 1 + label
         enddo
      enddo
   enddo
   !$omp end do
   deallocate(potx,poty,potz,potw)
   deallocate(Pvec)
   deallocate(rdist)
   !$omp end parallel
   tgb0 = omp_get_wtime()
   tgb1 = tgb0
   tgb2 = tgb0
   if (becke_dev) then
      block
         logical :: gok
         real(8),allocatable :: xyz(:,:), wv(:), Aat(:,:)
         integer,allocatable :: pa(:), pi0(:), pj0(:), fs0(:), fl0(:)
         integer :: k
         allocate(xyz(3,totGrid), wv(totGrid), pa(totGrid), Aat(3,natoms))
         allocate(pi0(max(1,n_pairs)), pj0(max(1,n_pairs)), fs0(natoms), fl0(max(1,size(far_j_list))))
         !$omp parallel do
         do k = 1,totGrid
            xyz(:,k) = Grids(k)%coor
            wv(k) = Grids(k)%weight
            pa(k) = pt_atom(k) - 1
         enddo
         !$omp end parallel do
         do k = 1,natoms
            Aat(:,k) = atoms(k)%coor*ans2bohr
         enddo
         if (n_pairs .gt. 0) then
            pi0(1:n_pairs) = pair_i - 1 ; pj0(1:n_pairs) = pair_j - 1
         endif
         fs0 = far_j_start - 1
         if (size(far_j_list) .gt. 0) fl0(1:size(far_j_list)) = far_j_list - 1
         gok = .false.
         tgb1 = omp_get_wtime()
         tgb2 = omp_get_wtime()
         if (gok) then
            !$omp parallel do
            do k = 1,totGrid
               Grids(k)%weight = wv(k)
            enddo
            !$omp end parallel do
         else
            !$omp parallel private(k, ii, jj, ip, rdist, Pvec, rmiu, tmps, sij, far_jj, iatm, bfrac)
            allocate(Pvec(natoms), rdist(natoms))
            !$omp do schedule(static)
            do k = 1,totGrid
               iatm = pt_atom(k)
               do ii = 1,natoms
                  rdist(ii) = dsqrt(sum((Grids(k)%coor - atoms(ii)%coor*ans2bohr)**2))
               enddo
               if (.not. becke_pairs) then
                  call becke_point_fraction(natoms, rdist, Rij, Rinv, aij_mat, iatm, adj_start, adj_list, far_j_start, &
                                            far_j_count, far_j_list, PAIR_CUTOFF, bfrac)
                  Grids(k)%weight = Grids(k)%weight*bfrac
                  cycle
               endif
               Pvec = 1.0D0
               do ip = 1,n_pairs
                  ii = pair_i(ip)
                  jj = pair_j(ip)
                  rmiu = (rdist(ii)-rdist(jj))/Rij(ii,jj)
                  rmiu = rmiu + aij_mat(ii,jj)*(1-rmiu**2)
                  tmps = 1.5D0 *(rmiu) - 0.5D0*(rmiu)**3
                  tmps = 1.5D0 *(tmps) - 0.5D0*(tmps)**3
                  tmps = 1.5D0 *(tmps) - 0.5D0*(tmps)**3
                  sij = 0.5D0 * (1-tmps)
                  Pvec(ii) = Pvec(ii) * sij
                  Pvec(jj) = Pvec(jj) * (1.0D0 - sij)
               enddo
               do ip = far_j_start(iatm),far_j_start(iatm)+far_j_count(iatm)-1
                  far_jj = far_j_list(ip)
                  rmiu = (rdist(iatm)-rdist(far_jj))/Rij(iatm,far_jj)
                  rmiu = rmiu + aij_mat(iatm,far_jj)*(1-rmiu**2)
                  tmps = 1.5D0 *(rmiu) - 0.5D0*(rmiu)**3
                  tmps = 1.5D0 *(tmps) - 0.5D0*(tmps)**3
                  tmps = 1.5D0 *(tmps) - 0.5D0*(tmps)**3
                  sij = 0.5D0 * (1-tmps)
                  Pvec(iatm) = Pvec(iatm) * sij
                  Pvec(far_jj) = Pvec(far_jj) * (1.0D0 - sij)
               enddo
               Grids(k)%weight = Grids(k)%weight*Pvec(iatm)/sum(Pvec)
            enddo
            !$omp end do
            deallocate(Pvec, rdist)
            !$omp end parallel
         endif
         deallocate(xyz, wv, pa, Aat, pi0, pj0, fs0, fl0)
      end block
      deallocate(pt_atom)
   endif
   deallocate(grdRec)
   deallocate(atom_offset)
   deallocate(Rij)
   deallocate(aij_mat)
   deallocate(Rinv, Aat_b, adj_start, adj_list)
   deallocate(pair_i,pair_j)
   deallocate(far_j_list,far_j_start,far_j_count)
   tg2 = omp_get_wtime()
   if (engine_verbose .ge. 2 .and. becke_dev) print '(A,3F8.2)', &
      '  grid, device Becke (s): points / weights / rest', tgb0 - tg1, tgb2 - tgb1, tg2 - tgb2

   call spatial_sort_grid(totGrid)
   tg3 = omp_get_wtime()
   if (engine_verbose .ge. 2) print '(A,I9,A,I7,A,3F8.2)', '  grid: points', totGrid, '  atom pairs', n_pairs, &
      '  count / points+Becke / sort (s)', tg1 - tg0, tg2 - tg1, tg3 - tg2
end subroutine

subroutine becke_point_fraction(natoms, rd, Rij, Rinv, aij, iown, adj_start, adj_list, far_start, far_count, far_list, pcut, frac)
implicit none
integer,intent(in) :: natoms, iown
real(8),intent(in) :: rd(natoms), Rij(natoms,natoms), Rinv(natoms,natoms), aij(natoms,natoms), pcut
integer,intent(in) :: adj_start(natoms+1), adj_list(*), far_start(natoms), far_count(natoms), far_list(*)
real(8),intent(out) :: frac
real(8),parameter :: BECKE_MU_CUT = 0.995d0
integer :: k, n, ia
real(8) :: mu, pk, ptot, pown, rdk
logical :: dead

n = minloc(rd, 1)
ptot = 0.0d0
pown = 0.0d0
do k = 1, natoms
   rdk = rd(k)
   if (k .ne. n) then
      if (Rij(k,n) .lt. pcut .or. k .eq. iown .or. n .eq. iown) then
         mu = (rdk - rd(n))*Rinv(k,n)
         mu = mu + aij(k,n)*(1.0d0 - mu*mu)
         if (mu .ge. BECKE_MU_CUT) cycle
      endif
   endif
   pk = 1.0d0
   dead = .false.
   do ia = adj_start(k), adj_start(k+1) - 1
      call cell(adj_list(ia))
      if (dead) exit
   enddo
   if (.not. dead) then
      if (k .eq. iown) then
         do ia = far_start(k), far_start(k) + far_count(k) - 1
            call cell(far_list(ia))
            if (dead) exit
         enddo
      else if (Rij(k,iown) .ge. pcut) then
         call cell(iown)
      endif
   endif
   if (dead) pk = 0.0d0
   ptot = ptot + pk
   if (k .eq. iown) pown = pk
enddo
frac = pown/ptot

contains

   subroutine cell(j)
   integer,intent(in) :: j
   real(8) :: m, t
   m = (rdk - rd(j))*Rinv(k,j)
   m = m + aij(k,j)*(1.0d0 - m*m)
   if (m .le. -BECKE_MU_CUT) return
   if (m .ge. BECKE_MU_CUT) then
      dead = .true.
      return
   endif
   t = 1.5d0*m - 0.5d0*m*m*m
   t = 1.5d0*t - 0.5d0*t*t*t
   t = 1.5d0*t - 0.5d0*t*t*t
   pk = pk*0.5d0*(1.0d0 - t)
   end subroutine cell
end subroutine becke_point_fraction

subroutine becke_partition_all_pairs(natoms, npts, coor, atom_of, w, acoor, Rij, aij_mat)
use omp_lib, only: omp_get_wtime
implicit none
integer,intent(in) :: natoms, npts, atom_of(npts)
real(8),intent(in) :: coor(3,npts), acoor(3,natoms), Rij(natoms,natoms), aij_mat(natoms,natoms)
real(8),intent(inout) :: w(npts)
real(8),allocatable :: Rinv(:,:), wv(:), rdist(:)
integer,allocatable :: pi0(:), pj0(:), pa0(:), fs0(:), fc0(:), fl0(:)
integer,allocatable :: adj_start(:), adj_list(:), far_start(:), far_count(:), far_list(:)
integer :: ii, jj, kk, npr, k_adj
real(8) :: bfrac
logical :: gok

gok = .false.
if (gok) return
allocate(Rinv(natoms,natoms), adj_start(natoms+1), adj_list(max(1, natoms*(natoms-1))), far_start(natoms), far_count(natoms), &
         far_list(1))
Rinv = 0.0d0
do ii = 1,natoms
   adj_start(ii) = 1 + (ii-1)*(natoms-1)
   k_adj = adj_start(ii)
   do jj = 1,natoms
      if (jj .eq. ii) cycle
      Rinv(ii,jj) = 1.0d0/Rij(ii,jj)
      adj_list(k_adj) = jj
      k_adj = k_adj + 1
   enddo
enddo
adj_start(natoms+1) = 1 + natoms*(natoms-1)
far_start = 1
far_count = 0
far_list = 0
!$omp parallel private(rdist, ii, bfrac, kk)
allocate(rdist(natoms))
!$omp do schedule(dynamic, 256)
do kk = 1,npts
   do ii = 1,natoms
      rdist(ii) = dsqrt(sum((coor(:,kk) - acoor(:,ii))**2))
   enddo
   call becke_point_fraction(natoms, rdist, Rij, Rinv, aij_mat, atom_of(kk), adj_start, adj_list, far_start, far_count, &
                             far_list, 1.0d30, bfrac)
   w(kk) = w(kk)*bfrac
enddo
!$omp end do
deallocate(rdist)
!$omp end parallel
end subroutine becke_partition_all_pairs

subroutine gridgen_nlc(nrad, nsph, npts, coor_out, weight_out, coor_in, per_atom_period_scale, intacc_eps)
use MOL_info
use GRID_info, only: xcgrid_prune_sphpot, gridgen_nlc_atom_of, xcgrid_m3_radial
implicit none
INCLUDE 'parameter.h'
integer,intent(in) :: nrad, nsph
integer,intent(out) :: npts
real(8),allocatable,intent(out) :: coor_out(:,:), weight_out(:)
real(8),optional,intent(in) :: coor_in(3,natoms)
logical,optional,intent(in) :: per_atom_period_scale
real(8),optional,intent(in) :: intacc_eps
logical :: use_per_atom, use_intacc
integer :: row_i
integer :: nrad_atom(natoms), nsph_atom(natoms), nr_quarter_atom(natoms)
integer :: atom_pts_i(natoms), atom_off(natoms), period_i
real(8) :: Rij(natoms,natoms), aij_mat(natoms,natoms)
real(8) :: acoor(3,natoms)
real(8) :: parm, radx, radr, radw, chi, uij, aij
real(8) :: potx(1202),poty(1202),potz(1202),potw(1202)
real(8) :: rdist(natoms), Pvec(natoms), rmiu, tmps, sij
logical :: nlc_pairs
character(len=8) :: nlc_env
integer :: iatm, i, j, Ntemp, ii, jj, ip, label
integer :: nr_quarter, cursphpot, atom_pts

if (present(coor_in)) then
   if (engine_verbose .ge. 2) then
      print *, "NLC gen present coor_in, natoms=",natoms
      call flush(6)
   endif
   acoor = coor_in
else
   do iatm = 1,natoms
      acoor(:,iatm) = atoms(iatm)%coor*ans2bohr
   enddo
endif

nlc_pairs = .false.
call get_environment_variable("ENGINE_XC_BECKE_PAIRS", nlc_env)
if (len_trim(nlc_env) > 0 .and. trim(nlc_env) /= '0') nlc_pairs = .true.
use_per_atom = present(per_atom_period_scale)
if (use_per_atom) use_per_atom = per_atom_period_scale
use_intacc = present(intacc_eps)
do iatm = 1,natoms
   nrad_atom(iatm) = nrad
   nsph_atom(iatm) = nsph
   if (use_intacc) then
      if (atoms(iatm)%charge .le. 2) then
         row_i = 1
      else if (atoms(iatm)%charge .le. 10) then
         row_i = 2
      else if (atoms(iatm)%charge .le. 18) then
         row_i = 3
      else if (atoms(iatm)%charge .le. 36) then
         row_i = 4
      else if (atoms(iatm)%charge .le. 54) then
         row_i = 5
      else if (atoms(iatm)%charge .le. 86) then
         row_i = 6
      else
         row_i = 7
      endif
      nrad_atom(iatm) = max(1, int(intacc_eps*15.0d0 - 40.0d0 + 5.0d0*row_i))
   endif
   if (use_per_atom) then
      if (atoms(iatm)%charge .le. 10) then
         period_i = 2
      else if (atoms(iatm)%charge .le. 18) then
         period_i = 3
      else if (atoms(iatm)%charge .le. 36) then
         period_i = 4
      else if (atoms(iatm)%charge .le. 54) then
         period_i = 5
      else
         period_i = 6
      endif
      if (period_i .ge. 3) nrad_atom(iatm) = nrad_atom(iatm)*3
      if (period_i .ge. 4) nsph_atom(iatm) = 974
   endif
   nr_quarter_atom(iatm) = max(1,nrad_atom(iatm)/4)
enddo
npts = 0
do iatm = 1,natoms
   atom_pts_i(iatm) = 0
   do i = 1,nrad_atom(iatm)
      atom_pts_i(iatm) = atom_pts_i(iatm) + xcgrid_prune_sphpot(nsph_atom(iatm), i, nr_quarter_atom(iatm))
   enddo
   atom_off(iatm) = npts
   npts = npts + atom_pts_i(iatm)
enddo
if (engine_verbose .ge. 2) then
   print *, "NLC gen nrad=",nrad," nsph=",nsph," npts=",npts," (pruned from ",natoms*nrad*nsph,")"
   if (use_per_atom) print *, "NLC gen per-atom period scaling active"
   call flush(6)
endif
allocate(coor_out(3,npts))
allocate(weight_out(npts))
if (allocated(gridgen_nlc_atom_of)) deallocate(gridgen_nlc_atom_of)
allocate(gridgen_nlc_atom_of(npts))

Rij = 0.0d0
aij_mat = 0.0d0
do ii = 1,natoms
   do jj = 1,natoms
      if (ii .eq. jj) cycle
      Rij(ii,jj) = dsqrt(sum((acoor(:,ii) - acoor(:,jj))**2))
      chi = covrad(atoms(ii)%charge)/covrad(atoms(jj)%charge)
      uij = (chi-1)/(chi+1)
      aij = uij/(uij**2 -1)
      if (aij >  0.5)  aij = 0.5
      if (aij < -0.5)  aij = -0.5
      aij_mat(ii,jj) = aij
   enddo
enddo

!$omp parallel do default(shared) private(iatm,parm,i,cursphpot,potx,poty,potz,potw,Ntemp) &
!$omp&   private(radx,radr,radw,j,label,ii,jj,rdist,Pvec,rmiu,tmps,sij) schedule(dynamic)
do iatm = 1,natoms
   label = atom_off(iatm)
   do i = 1,nrad_atom(iatm)
      cursphpot = xcgrid_prune_sphpot(nsph_atom(iatm), i, nr_quarter_atom(iatm))
      call ld_dispatch(cursphpot, potx,poty,potz,potw, Ntemp)
      call xcgrid_m3_radial(int(atoms(iatm)%charge), i, nrad_atom(iatm), radr, radw)
      do j = 1,Ntemp
         label = label + 1
         coor_out(1,label) = radr*potx(j) + acoor(1,iatm)
         coor_out(2,label) = radr*poty(j) + acoor(2,iatm)
         coor_out(3,label) = radr*potz(j) + acoor(3,iatm)
         gridgen_nlc_atom_of(label) = iatm
         if (.not. nlc_pairs) then
            weight_out(label) = radw*potw(j)
            cycle
         endif
         do ii = 1,natoms
            rdist(ii) = dsqrt(sum((coor_out(:,label) - acoor(:,ii))**2))
         enddo
         Pvec = 1.0d0
         do ii = 1,natoms-1
            do jj = ii+1,natoms
               rmiu = (rdist(ii)-rdist(jj))/Rij(ii,jj)
               rmiu = rmiu + aij_mat(ii,jj)*(1-rmiu**2)
               tmps = 1.5d0*rmiu - 0.5d0*rmiu**3
               tmps = 1.5d0*tmps  - 0.5d0*tmps**3
               tmps = 1.5d0*tmps  - 0.5d0*tmps**3
               sij = 0.5d0*(1-tmps)
               Pvec(ii) = Pvec(ii)*sij
               Pvec(jj) = Pvec(jj)*(1.0d0-sij)
            enddo
         enddo
         weight_out(label) = radw*potw(j)*Pvec(iatm)/sum(Pvec)
      enddo
   enddo
enddo
!$omp end parallel do
if (.not. nlc_pairs) call becke_partition_all_pairs(natoms, npts, coor_out, gridgen_nlc_atom_of, weight_out, acoor, Rij, aij_mat)

contains

subroutine ld_dispatch(nsph_in, px,py,pz,pw, nt)
   implicit none
   integer,intent(in) :: nsph_in
   real(8),intent(out) :: px(974),py(974),pz(974),pw(974)
   integer,intent(out) :: nt
   select case (nsph_in)
   case (6);   call LD0006(px,py,pz,pw,nt)
   case (14);  call LD0014(px,py,pz,pw,nt)
   case (26);  call LD0026(px,py,pz,pw,nt)
   case (38);  call LD0038(px,py,pz,pw,nt)
   case (50);  call LD0050(px,py,pz,pw,nt)
   case (74);  call LD0074(px,py,pz,pw,nt)
   case (86);  call LD0086(px,py,pz,pw,nt)
   case (110); call LD0110(px,py,pz,pw,nt)
   case (146); call LD0146(px,py,pz,pw,nt)
   case (170); call LD0170(px,py,pz,pw,nt)
   case (194); call LD0194(px,py,pz,pw,nt)
   case (230); call LD0230(px,py,pz,pw,nt)
   case (266); call LD0266(px,py,pz,pw,nt)
   case (302); call LD0302(px,py,pz,pw,nt)
   case (350); call LD0350(px,py,pz,pw,nt)
   case (434); call LD0434(px,py,pz,pw,nt)
   case (590); call LD0590(px,py,pz,pw,nt)
   case (770); call LD0770(px,py,pz,pw,nt)
   case (974); call LD0974(px,py,pz,pw,nt)
   case default
      print *, "gridgen_nlc: unsupported spherical order", nsph_in, "- using 110"
      call LD0110(px,py,pz,pw,nt)
   end select
end subroutine ld_dispatch

end subroutine gridgen_nlc

subroutine gridgen_nlc_subset(nrad, nsph, atom_list, n_list, npts, coor_out, weight_out, atom_of_out, coor_in)
use MOL_info
use GRID_info, only: xcgrid_prune_sphpot, gridgen_nlc_atom_of, xcgrid_m3_radial
implicit none
INCLUDE 'parameter.h'
integer,intent(in) :: nrad, nsph, n_list
integer,intent(in) :: atom_list(n_list)
integer,intent(out) :: npts
real(8),allocatable,intent(out) :: coor_out(:,:), weight_out(:)
integer,allocatable,intent(out) :: atom_of_out(:)
real(8),optional,intent(in) :: coor_in(3,natoms)
real(8) :: Rij(natoms,natoms), aij_mat(natoms,natoms)
real(8) :: acoor(3,natoms)
real(8) :: parm, radx, radr, radw, chi, uij, aij
real(8) :: potx(1202),poty(1202),potz(1202),potw(1202)
real(8) :: rdist(natoms), Pvec(natoms), rmiu, tmps, sij
integer :: iatm, i, j, Ntemp, ii, jj, ip, label, ial
integer :: nr_quarter, cursphpot, atom_pts

if (present(coor_in)) then
   acoor = coor_in
else
   do iatm = 1,natoms
      acoor(:,iatm) = atoms(iatm)%coor*ans2bohr
   enddo
endif

nr_quarter = max(1,nrad/4)
atom_pts = 0
do i = 1,nrad
   atom_pts = atom_pts + xcgrid_prune_sphpot(nsph, i, nr_quarter)
enddo
npts = n_list*atom_pts
allocate(coor_out(3,npts))
allocate(weight_out(npts))
allocate(atom_of_out(npts))

Rij = 0.0d0
aij_mat = 0.0d0
do ii = 1,natoms
   do jj = 1,natoms
      if (ii .eq. jj) cycle
      Rij(ii,jj) = dsqrt(sum((acoor(:,ii) - acoor(:,jj))**2))
      chi = covrad(atoms(ii)%charge)/covrad(atoms(jj)%charge)
      uij = (chi-1)/(chi+1)
      aij = uij/(uij**2 -1)
      if (aij >  0.5)  aij = 0.5
      if (aij < -0.5)  aij = -0.5
      aij_mat(ii,jj) = aij
   enddo
enddo

label = 0
do ial = 1,n_list
   iatm = atom_list(ial)
   do i = 1,nrad
      cursphpot = xcgrid_prune_sphpot(nsph, i, nr_quarter)
      call ld_dispatch_sub(cursphpot, potx,poty,potz,potw, Ntemp)
      call xcgrid_m3_radial(int(atoms(iatm)%charge), i, nrad, radr, radw)
      do j = 1,Ntemp
         label = label + 1
         coor_out(1,label) = radr*potx(j) + acoor(1,iatm)
         coor_out(2,label) = radr*poty(j) + acoor(2,iatm)
         coor_out(3,label) = radr*potz(j) + acoor(3,iatm)
         atom_of_out(label) = iatm
         do ii = 1,natoms
            rdist(ii) = dsqrt(sum((coor_out(:,label) - acoor(:,ii))**2))
         enddo
         Pvec = 1.0d0
         do ii = 1,natoms-1
            do jj = ii+1,natoms
               rmiu = (rdist(ii)-rdist(jj))/Rij(ii,jj)
               rmiu = rmiu + aij_mat(ii,jj)*(1-rmiu**2)
               tmps = 1.5d0*rmiu - 0.5d0*rmiu**3
               tmps = 1.5d0*tmps  - 0.5d0*tmps**3
               tmps = 1.5d0*tmps  - 0.5d0*tmps**3
               sij = 0.5d0*(1-tmps)
               Pvec(ii) = Pvec(ii)*sij
               Pvec(jj) = Pvec(jj)*(1.0d0-sij)
            enddo
         enddo
         weight_out(label) = radw*potw(j)*Pvec(iatm)/sum(Pvec)
      enddo
   enddo
enddo

contains

subroutine ld_dispatch_sub(nsph_in, px,py,pz,pw, nt)
   implicit none
   integer,intent(in) :: nsph_in
   real(8),intent(out) :: px(974),py(974),pz(974),pw(974)
   integer,intent(out) :: nt
   select case (nsph_in)
   case (6);   call LD0006(px,py,pz,pw,nt)
   case (14);  call LD0014(px,py,pz,pw,nt)
   case (26);  call LD0026(px,py,pz,pw,nt)
   case (38);  call LD0038(px,py,pz,pw,nt)
   case (50);  call LD0050(px,py,pz,pw,nt)
   case (74);  call LD0074(px,py,pz,pw,nt)
   case (86);  call LD0086(px,py,pz,pw,nt)
   case (110); call LD0110(px,py,pz,pw,nt)
   case (146); call LD0146(px,py,pz,pw,nt)
   case (170); call LD0170(px,py,pz,pw,nt)
   case (194); call LD0194(px,py,pz,pw,nt)
   case (230); call LD0230(px,py,pz,pw,nt)
   case (266); call LD0266(px,py,pz,pw,nt)
   case (302); call LD0302(px,py,pz,pw,nt)
   case (350); call LD0350(px,py,pz,pw,nt)
   case (434); call LD0434(px,py,pz,pw,nt)
   case (590); call LD0590(px,py,pz,pw,nt)
   case (770); call LD0770(px,py,pz,pw,nt)
   case (974); call LD0974(px,py,pz,pw,nt)
   case default
      print *, "gridgen_nlc_subset: unsupported spherical order", nsph_in, "- using 110"
      call LD0110(px,py,pz,pw,nt)
   end select
end subroutine ld_dispatch_sub

end subroutine gridgen_nlc_subset

subroutine vv10_nlc_weight_gradient(np, coor, atom_of, nper, rho, eps, wquad, beta_v, gv_wt, dwdr_out, treutler_aij)
use MOL_info
use GRID_info, only: cosx_becke_treutler
implicit none
INCLUDE 'parameter.h'
integer,intent(in) :: np, nper
real(8),intent(in) :: coor(3,np)
integer,intent(in) :: atom_of(np)
real(8),intent(in) :: rho(np), eps(np), wquad(np), beta_v
real(8),intent(out) :: gv_wt(natoms,3)
real(8),optional,intent(out) :: dwdr_out(3,natoms,np)
logical,optional,intent(in) :: treutler_aij
logical :: use_tr

real(8) :: Rij(natoms,natoms), aij_mat(natoms,natoms)
real(8) :: acoor(3,natoms)
real(8) :: chi, uij_v, aij
integer :: i2, jj2
real(8),parameter :: SAFE_S_FLOOR = 1.0d-280
real(8),allocatable :: invR(:,:), ge(:,:,:)

use_tr = cosx_becke_treutler
if (present(treutler_aij)) use_tr = treutler_aij
do i2 = 1,natoms
   acoor(:,i2) = atoms(i2)%coor*ans2bohr
enddo
Rij = 0.0d0
aij_mat = 0.0d0
do i2 = 1,natoms
   do jj2 = 1,natoms
      if (i2 .eq. jj2) cycle
      Rij(i2,jj2) = dsqrt(sum((acoor(:,i2)-acoor(:,jj2))**2))
      chi = covrad(atoms(i2)%charge)/covrad(atoms(jj2)%charge)
      if (use_tr) chi = sqrt(chi)
      uij_v = (chi-1.0d0)/(chi+1.0d0)
      aij = uij_v/(uij_v**2-1.0d0)
      if (aij >  0.5d0) aij =  0.5d0
      if (aij < -0.5d0) aij = -0.5d0
      aij_mat(i2,jj2) = aij
   enddo
enddo

gv_wt = 0.0d0
if (present(dwdr_out)) dwdr_out = 0.0d0

allocate(invR(natoms,natoms), ge(natoms,natoms,3))
invR = 0.0d0
ge = 0.0d0
do jj2 = 1,natoms
   do i2 = 1,natoms
      if (i2 .eq. jj2) cycle
      invR(i2,jj2) = 1.0d0/Rij(i2,jj2)
      ge(i2,jj2,:) = (acoor(:,i2)-acoor(:,jj2))*invR(i2,jj2)**2
   enddo
enddo

!$omp parallel do schedule(dynamic) reduction(+:gv_wt)
do i2 = 1,np
   block
      integer :: O, A, B, C, dd
      real(8) :: rdist(natoms), uvec(3,natoms)
      real(8) :: mu(natoms,natoms), sAB(natoms,natoms), gfac(natoms,natoms)
      real(8) :: x1, x2, x3
      real(8) :: Pvec(natoms), sumP
      real(8) :: factor, t, tm, a1, a2, bs(3), cc(3), S1, S2, dsumP, dlogPO, val, acc(3)

      if (dabs(wquad(i2)) .lt. SAFE_S_FLOOR) cycle
      O = atom_of(i2)
      do A = 1,natoms
         rdist(A) = dsqrt(sum((coor(:,i2)-acoor(:,A))**2))
         uvec(:,A) = (coor(:,i2)-acoor(:,A))/rdist(A)
      enddo
      do B = 1,natoms
         do A = 1,natoms
            if (A .eq. B) then
               mu(A,B) = 0.0d0 ; sAB(A,B) = 1.0d0 ; gfac(A,B) = 0.0d0
               cycle
            endif
            mu(A,B) = (rdist(A)-rdist(B))/Rij(A,B)
            x1 = mu(A,B) + aij_mat(A,B)*(1.0d0-mu(A,B)**2)
            x2 = 1.5d0*x1 - 0.5d0*x1**3
            x3 = 1.5d0*x2 - 0.5d0*x2**3
            sAB(A,B) = 0.5d0*(1.0d0 - (1.5d0*x3-0.5d0*x3**3))
            if (sAB(A,B) .lt. SAFE_S_FLOOR) then
               gfac(A,B) = 0.0d0
            else
               gfac(A,B) = -1.6875d0*(1.0d0-x1**2)*(1.0d0-x2**2)*(1.0d0-x3**2) &
                           *(1.0d0 - 2.0d0*aij_mat(A,B)*mu(A,B))/sAB(A,B)
            endif
         enddo
      enddo
      Pvec = 1.0d0
      do B = 1,natoms
         do A = 1,natoms
            Pvec(A) = Pvec(A)*sAB(A,B)
         enddo
      enddo
      sumP = sum(Pvec)
      factor = rho(i2)*(2.0d0*eps(i2)-beta_v)

      acc = 0.0d0
      do C = 1,natoms
         if (C .eq. O) cycle
         a1 = 0.0d0 ; bs = 0.0d0
         do A = 1,natoms
            t = Pvec(A)*gfac(A,C)
            a1 = a1 + t*invR(A,C)
            tm = t*mu(A,C)
            bs(1) = bs(1) + tm*ge(A,C,1)
            bs(2) = bs(2) + tm*ge(A,C,2)
            bs(3) = bs(3) + tm*ge(A,C,3)
         enddo
         a2 = 0.0d0 ; cc = 0.0d0
         do B = 1,natoms
            t = gfac(C,B)
            a2 = a2 + t*invR(C,B)
            tm = t*mu(C,B)
            cc(1) = cc(1) + tm*ge(C,B,1)
            cc(2) = cc(2) + tm*ge(C,B,2)
            cc(3) = cc(3) + tm*ge(C,B,3)
         enddo
         do dd = 1,3
            S1 = uvec(dd,C)*a1 + bs(dd)
            S2 = -uvec(dd,C)*a2 - cc(dd)
            dsumP = S1 + Pvec(C)*S2
            dlogPO = gfac(O,C)*(uvec(dd,C)*invR(O,C) + mu(O,C)*ge(O,C,dd))
            if (sumP .gt. 0.0d0) then
               val = wquad(i2)*(dlogPO - dsumP/sumP)
            else
               val = wquad(i2)*dlogPO
            endif
            gv_wt(C,dd) = gv_wt(C,dd) + factor*val
            acc(dd) = acc(dd) + val
            if (present(dwdr_out)) dwdr_out(dd,C,i2) = val
         enddo
      enddo
      do dd = 1,3
         gv_wt(O,dd) = gv_wt(O,dd) - factor*acc(dd)
         if (present(dwdr_out)) dwdr_out(dd,O,i2) = -acc(dd)
      enddo
   end block
enddo
!$omp end parallel do
deallocate(invR, ge)

end subroutine vv10_nlc_weight_gradient

subroutine atom_pair_geom(acoor, Rij, aij_mat)
use MOL_info
use GRID_info, only: cosx_becke_treutler
implicit none
INCLUDE 'parameter.h'
real(8),intent(in) :: acoor(3,natoms)
real(8),intent(out) :: Rij(natoms,natoms), aij_mat(natoms,natoms)
real(8) :: chi, uij_v, aij
integer :: i, p
Rij = 0.0d0 ; aij_mat = 0.0d0
do i = 1,natoms
   do p = 1,natoms
      if (i .eq. p) cycle
      Rij(i,p) = dsqrt(sum((acoor(:,i)-acoor(:,p))**2))
      chi = covrad(atoms(i)%charge)/covrad(atoms(p)%charge)
      if (cosx_becke_treutler) chi = sqrt(chi)
      uij_v = (chi-1.0d0)/(chi+1.0d0)
      aij = uij_v/(uij_v**2-1.0d0)
      if (aij >  0.5d0) aij =  0.5d0
      if (aij < -0.5d0) aij = -0.5d0
      aij_mat(i,p) = aij
   enddo
enddo
end subroutine atom_pair_geom

subroutine becke_fractions(np, coor, atom_of, acoor, Rij, aij_mat, frac)
use MOL_info
implicit none
INCLUDE 'parameter.h'
integer,intent(in) :: np
real(8),intent(in) :: coor(3,*)
integer,intent(in) :: atom_of(*)
real(8),intent(in) :: acoor(3,natoms), Rij(natoms,natoms), aij_mat(natoms,natoms)
real(8),intent(out) :: frac(*)
integer :: p, O, A, B
real(8) :: rdist(natoms), Pvec(natoms), mu, x1, x2, x3, sv
do p = 1,np
   O = atom_of(p)
   do A = 1,natoms
      rdist(A) = dsqrt(sum((coor(:,p)-acoor(:,A))**2))
   enddo
   Pvec = 1.0d0
   do A = 1,natoms
      do B = 1,natoms
         if (A .eq. B) cycle
         mu = (rdist(A)-rdist(B))/Rij(A,B)
         x1 = mu + aij_mat(A,B)*(1.0d0-mu**2)
         x2 = 1.5d0*x1 - 0.5d0*x1**3
         x3 = 1.5d0*x2 - 0.5d0*x2**3
         sv = 0.5d0*(1.0d0-(1.5d0*x3-0.5d0*x3**3))
         Pvec(A) = Pvec(A)*sv
      enddo
   enddo
   frac(p) = Pvec(O)/sum(Pvec)
enddo
end subroutine becke_fractions

subroutine vv10_nlc_weight_hessian(np, coor, atom_of, wquad, fct, hess_out)
use MOL_info
implicit none
integer,intent(in) :: np
real(8),intent(in) :: coor(3,np)
integer,intent(in) :: atom_of(np)
real(8),intent(in) :: wquad(np), fct(np)
real(8),intent(out) :: hess_out(natoms,3,natoms,3)
call vv10_nlc_weight_hessian_multi(np, coor, atom_of, wquad, 1, fct, hess_out)
end subroutine vv10_nlc_weight_hessian

subroutine vv10_nlc_weight_hessian_multi(np, coor, atom_of, wquad, nf, fct, hess_out)
use MOL_info
implicit none
INCLUDE 'parameter.h'
integer,intent(in) :: np, nf
real(8),intent(in) :: coor(3,np)
integer,intent(in) :: atom_of(np)
real(8),intent(in) :: wquad(np), fct(np,nf)
real(8),intent(out) :: hess_out(natoms,3,natoms,3,nf)
real(8) :: acoor(3,natoms), Rij(natoms,natoms), aij_mat(natoms,natoms)
real(8),allocatable :: hloc(:,:,:,:,:)
integer :: i2, ii, tid
integer :: omp_get_thread_num, omp_get_num_threads
external :: omp_get_thread_num, omp_get_num_threads
hess_out = 0.0d0
do ii = 1,natoms ; acoor(:,ii) = atoms(ii)%coor*ans2bohr ; enddo
call atom_pair_geom(acoor, Rij, aij_mat)
!$omp parallel default(shared) private(i2, hloc, tid)
allocate(hloc(natoms,3,natoms,3,nf))
hloc = 0.0d0
!$omp do schedule(static)
do i2 = 1,np
   if (all(fct(i2,:) .eq. 0.0d0)) cycle
   call weight_hess_point(i2, np, nf, coor, atom_of, wquad, fct, acoor, Rij, aij_mat, hloc)
enddo
!$omp end do
do tid = 0, omp_get_num_threads()-1
   !$omp barrier
   if (omp_get_thread_num() .eq. tid) hess_out = hess_out + hloc
enddo
deallocate(hloc)
!$omp end parallel
end subroutine vv10_nlc_weight_hessian_multi

subroutine weight_hess_point(i2, np, nf, coor, atom_of, wquad, fct, acoor, Rij, aij_mat, hess_out)
use MOL_info
implicit none
INCLUDE 'parameter.h'
integer,intent(in) :: i2, np, nf
real(8),intent(in) :: coor(3,*)
integer,intent(in) :: atom_of(*)
real(8),intent(in) :: wquad(*), fct(np,nf)
real(8),intent(in) :: acoor(3,natoms), Rij(natoms,natoms), aij_mat(natoms,natoms)
real(8),intent(inout) :: hess_out(natoms,3,natoms,3,nf)
real(8),parameter :: SAFE_S_FLOOR = 1.0d-280, MU_CUT = 0.995d0, GCUT = 1.0d-11
real(8),allocatable,save :: rdist(:), uvec(:,:), Pv(:), sP(:,:), gP(:,:), gpP(:,:), mP(:,:), wk(:)
integer,allocatable,save :: act(:), lut(:), tl(:), pl(:,:)
!$omp threadprivate(rdist, uvec, Pv, sP, gP, gpP, mP, wk, act, lut, tl, pl)
real(8) :: muAB, x1, x2, x3, f3, q, p1, p2, p3, x1p, x2p, x3p, dpp, sumP, smx
integer :: Oi, A, B, n, na, ia, npr, nt, ib, ns, sg(natoms)
logical :: isact(natoms)
if (dabs(wquad(i2)) .lt. SAFE_S_FLOOR) return
if (allocated(rdist)) then
   if (size(rdist) .ne. natoms) deallocate(rdist, uvec, Pv, sP, gP, gpP, mP, wk, act, lut, tl, pl)
endif
if (.not. allocated(rdist)) then
   allocate(rdist(natoms), uvec(3,natoms), Pv(natoms), act(natoms), lut(natoms), tl(natoms))
   allocate(sP(natoms,natoms), gP(natoms,natoms), gpP(natoms,natoms), mP(natoms,natoms))
   allocate(wk(1), pl(2,natoms*natoms))
   lut = 0
endif
Oi = atom_of(i2)
n = 1
do A = 1,natoms
   rdist(A) = dsqrt(sum((coor(:,i2)-acoor(:,A))**2))
   uvec(:,A) = (coor(:,i2)-acoor(:,A))/rdist(A)
   if (rdist(A) .lt. rdist(n)) n = A
enddo
isact = .false.
na = 0
do A = 1,natoms
   if (A .ne. Oi .and. A .ne. n) then
      muAB = (rdist(A)-rdist(n))/Rij(A,n)
      muAB = muAB + aij_mat(A,n)*(1.0d0-muAB**2)
      if (muAB .ge. MU_CUT) cycle
   endif
   na = na + 1
   act(na) = A
   isact(A) = .true.
enddo
sumP = 0.0d0
do ia = 1,na
   A = act(ia)
   Pv(A) = 1.0d0
   do B = 1,natoms
      if (B .eq. A) cycle
      muAB = (rdist(A)-rdist(B))/Rij(A,B)
      mP(B,ia) = muAB
      x1 = muAB + aij_mat(A,B)*(1.0d0-muAB**2)
      x2 = 1.5d0*x1 - 0.5d0*x1**3
      x3 = 1.5d0*x2 - 0.5d0*x2**3
      f3 = 1.5d0*x3 - 0.5d0*x3**3
      sP(B,ia) = 0.5d0*(1.0d0-f3)
      q = 1.0d0 - 2.0d0*aij_mat(A,B)*muAB
      p1 = 1.0d0-x1*x1 ; p2 = 1.0d0-x2*x2 ; p3 = 1.0d0-x3*x3
      gP(B,ia) = -1.6875d0*p1*p2*p3*q
      x1p = q
      x2p = 1.5d0*p1*q
      x3p = 1.5d0*p2*x2p
      dpp = -2.0d0*( x1*x1p*p2*p3 + p1*x2*x2p*p3 + p1*p2*x3*x3p )
      gpP(B,ia) = -1.6875d0*(dpp*q - 2.0d0*aij_mat(A,B)*p1*p2*p3)
      Pv(A) = Pv(A)*sP(B,ia)
   enddo
   sumP = sumP + Pv(A)
enddo
npr = 0
nt = 0
do ia = 1,na
   A = act(ia)
   do B = 1,natoms
      if (B .eq. A) cycle
      if (isact(B) .and. B .lt. A) cycle
      smx = sumP
      if (A .ne. Oi .and. B .ne. Oi) then
         smx = Pv(A)
         if (isact(B)) smx = max(smx, Pv(B))
         if (smx .lt. 1.0d-11*sumP) cycle
      endif
      if (smx*max(dabs(gP(B,ia)), dabs(gpP(B,ia))) .lt. GCUT*sumP) then
         if (.not. (A .eq. Oi .and. sP(B,ia) .lt. 1.0d-3) .and. &
             .not. (B .eq. Oi .and. 1.0d0-sP(B,ia) .lt. 1.0d-3)) cycle
      endif
      npr = npr + 1
      pl(1,npr) = ia ; pl(2,npr) = B
      if (lut(A) .eq. 0 .and. A .ne. Oi) then
         nt = nt + 1 ; tl(nt) = A ; lut(A) = nt
      endif
      if (lut(B) .eq. 0 .and. B .ne. Oi) then
         nt = nt + 1 ; tl(nt) = B ; lut(B) = nt
      endif
   enddo
enddo
if (npr .gt. 0) then
   ns = 0
   do ia = 1,na
      if (act(ia) .ne. Oi .and. Pv(act(ia)) .lt. 1.0d-11*sumP) cycle
      ns = ns + 1
      sg(ns) = act(ia)
   enddo
   ib = 2*nt*ns*3 + 2*nt*3 + 18*nt*nt
   if (size(wk) .lt. ib) then
      deallocate(wk)
      allocate(wk(ib))
   endif
   call weight_hess_core(nt, wk(1), wk(1+9*nt*nt), wk(1+18*nt*nt), wk(1+18*nt*nt+ns*nt*3), wk(1+18*nt*nt+2*ns*nt*3), &
                         wk(1+18*nt*nt+2*ns*nt*3+3*nt))
endif
do ia = 1,nt
   lut(tl(ia)) = 0
enddo

contains

subroutine weight_hess_core(nt, D2l, D2s, DL, PD, DsumP, gW)
integer,intent(in) :: nt
real(8),intent(out) :: D2l(nt,3,nt,3), D2s(nt,3,nt,3), DL(ns,nt,3), PD(ns,nt,3), DsumP(nt,3), gW(nt,3)
real(8) :: ds(2,3), dm(2,3), d2s1(2,3,2,3), prA(3,3), prB(3,3), prR(3,3), vDel(2,3), vR(2,3), w3(3), rinv, caA(2), caB(2), cABv(2)
real(8) :: rA, rB, mAB, gv, gpv, dde, d2mu, ss, term, fac, dw, t1
integer :: k, u, v, m, idx(2), C, Cp, dd, ee, lA, lB, jb, ja, iaO
integer :: ria(natoms)
D2l = 0.0d0 ; D2s = 0.0d0 ; DL = 0.0d0
ria = 0
do k = 1,ns
   ria(sg(k)) = k
enddo
iaO = ria(Oi)
do k = 1,npr
   ia = pl(1,k) ; A = act(ia) ; B = pl(2,k)
   lA = lut(A) ; lB = lut(B)
   m = 0
   if (A .ne. Oi) then
      m = m + 1
      idx(m) = lA ; caA(m) = -1.0d0 ; caB(m) = 0.0d0 ; cABv(m) = 1.0d0
   endif
   if (B .ne. Oi) then
      m = m + 1
      idx(m) = lB ; caA(m) = 0.0d0 ; caB(m) = -1.0d0 ; cABv(m) = -1.0d0
   endif
   rA = rdist(A) ; rB = rdist(B) ; mAB = mP(B,ia)
   gv = gP(B,ia) ; gpv = gpP(B,ia)
   rinv = 1.0d0/Rij(A,B)
   w3 = (acoor(:,A)-acoor(:,B))*rinv
   do dd = 1,3
      do ee = 1,3
         dde = merge(1.0d0,0.0d0,dd .eq. ee)
         prA(dd,ee) = (dde - uvec(dd,A)*uvec(ee,A))/rA
         prB(dd,ee) = (dde - uvec(dd,B)*uvec(ee,B))/rB
         prR(dd,ee) = (dde - w3(dd)*w3(ee))*rinv
      enddo
   enddo
   do u = 1,m
      do dd = 1,3
         vDel(u,dd) = caA(u)*uvec(dd,A) - caB(u)*uvec(dd,B)
         vR(u,dd) = cABv(u)*w3(dd)
         dm(u,dd) = (vDel(u,dd) - mAB*vR(u,dd))*rinv
         ds(u,dd) = gv*dm(u,dd)
      enddo
   enddo
   do v = 1,m ; do u = 1,m
      do ee = 1,3 ; do dd = 1,3
         d2mu = (caA(u)*caA(v)*prA(dd,ee) - caB(u)*caB(v)*prB(dd,ee))*rinv &
                - (vDel(v,ee)*vR(u,dd) + vDel(u,dd)*vR(v,ee))*rinv*rinv &
                - mAB*cABv(u)*cABv(v)*prR(dd,ee)*rinv + 2.0d0*mAB*vR(u,dd)*vR(v,ee)*rinv*rinv
         d2s1(u,dd,v,ee) = gpv*dm(u,dd)*dm(v,ee) + gv*d2mu
      enddo ; enddo
   enddo ; enddo
   ss = sP(B,ia)
   ja = ria(A)
   if (ja .gt. 0 .and. ss .ge. SAFE_S_FLOOR) then
      do dd = 1,3 ; do u = 1,m
         DL(ja,idx(u),dd) = DL(ja,idx(u),dd) + ds(u,dd)/ss
      enddo ; enddo
      do ee = 1,3 ; do v = 1,m ; do dd = 1,3 ; do u = 1,m
         term = d2s1(u,dd,v,ee)/ss - ds(u,dd)*ds(v,ee)/ss**2
         D2s(idx(u),dd,idx(v),ee) = D2s(idx(u),dd,idx(v),ee) + Pv(A)*term
         if (A .eq. Oi) D2l(idx(u),dd,idx(v),ee) = D2l(idx(u),dd,idx(v),ee) + term
      enddo ; enddo ; enddo ; enddo
   endif
   jb = ria(B)
   ss = 1.0d0 - sP(B,ia)
   if (jb .gt. 0 .and. ss .ge. SAFE_S_FLOOR) then
      do dd = 1,3 ; do u = 1,m
         DL(jb,idx(u),dd) = DL(jb,idx(u),dd) - ds(u,dd)/ss
      enddo ; enddo
      do ee = 1,3 ; do v = 1,m ; do dd = 1,3 ; do u = 1,m
         term = -d2s1(u,dd,v,ee)/ss - ds(u,dd)*ds(v,ee)/ss**2
         D2s(idx(u),dd,idx(v),ee) = D2s(idx(u),dd,idx(v),ee) + Pv(B)*term
         if (B .eq. Oi) D2l(idx(u),dd,idx(v),ee) = D2l(idx(u),dd,idx(v),ee) + term
      enddo ; enddo ; enddo ; enddo
   endif
enddo
do dd = 1,3 ; do C = 1,nt ; do k = 1,ns
   PD(k,C,dd) = Pv(sg(k))*DL(k,C,dd)
enddo ; enddo ; enddo
do dd = 1,3 ; do C = 1,nt
   DsumP(C,dd) = sum(PD(:,C,dd))
enddo ; enddo
call dgemm('T','N',3*nt,3*nt,ns,1.0d0,PD,ns,DL,ns,1.0d0,D2s,3*nt)
fac = 1.0d0/sumP
do ee = 1,3 ; do C = 1,nt
   gW(C,ee) = DL(iaO,C,ee) - DsumP(C,ee)*fac
enddo ; enddo
do ee = 1,3 ; do Cp = 1,nt ; do dd = 1,3 ; do C = 1,nt
   D2s(C,dd,Cp,ee) = D2l(C,dd,Cp,ee) &
          - (D2s(C,dd,Cp,ee)*fac - DsumP(C,dd)*DsumP(Cp,ee)*fac*fac) + gW(C,dd)*gW(Cp,ee)
enddo ; enddo ; enddo ; enddo
do m = 1,nf
   dw = fct(i2,m)*wquad(i2)
   if (dw .eq. 0.0d0) cycle
   do ee = 1,3 ; do Cp = 1,nt ; do dd = 1,3
      t1 = 0.0d0
      do C = 1,nt
         hess_out(tl(C),dd,tl(Cp),ee,m) = hess_out(tl(C),dd,tl(Cp),ee,m) + dw*D2s(C,dd,Cp,ee)
         t1 = t1 + D2s(C,dd,Cp,ee)
      enddo
      hess_out(Oi,dd,tl(Cp),ee,m) = hess_out(Oi,dd,tl(Cp),ee,m) - dw*t1
      hess_out(tl(Cp),ee,Oi,dd,m) = hess_out(tl(Cp),ee,Oi,dd,m) - dw*t1
      hess_out(Oi,dd,Oi,ee,m) = hess_out(Oi,dd,Oi,ee,m) + dw*t1
   enddo ; enddo ; enddo
enddo
end subroutine weight_hess_core
end subroutine weight_hess_point

subroutine weight_fraction_F(np, coor0, atom_of, baseat, shift, fct, acoor, Rij, aij, frac, Fsum)
use MOL_info
implicit none
INCLUDE 'parameter.h'
integer,intent(in) :: np
real(8),intent(in) :: coor0(3,np), baseat(3,natoms), shift(3,natoms), fct(np)
integer,intent(in) :: atom_of(np)
real(8),intent(inout) :: acoor(3,natoms), Rij(natoms,natoms), aij(natoms,natoms), frac(np)
real(8),intent(out) :: Fsum
real(8) :: cc(3,np)
integer :: a, pp
do a = 1,natoms
   acoor(:,a) = (baseat(:,a) + shift(:,a)/ans2bohr)*ans2bohr
enddo
do pp = 1,np
   cc(:,pp) = coor0(:,pp) + shift(:,atom_of(pp))
enddo
call atom_pair_geom(acoor, Rij, aij)
call becke_fractions(np, cc, atom_of, acoor, Rij, aij, frac)
Fsum = sum(fct*frac)
end subroutine weight_fraction_F

subroutine vv10_nlc_weight_hessian_selftest()
use MOL_info
implicit none
INCLUDE 'parameter.h'
integer,parameter :: NPPA = 2
real(8),parameter :: HFDTEST = 1.0d-4
real(8),allocatable :: coor0(:,:), wquad(:), frac(:), fct(:), baseat(:,:)
integer,allocatable :: atom_of(:)
real(8),allocatable :: acoor(:,:), Rij(:,:), aij(:,:), hess(:,:,:,:), hfd(:,:,:,:)
real(8) :: shift(3,natoms), Fp, Fm, F0, Fpp, Fpm, Fmp, Fmm, gfd, xmax, xerr, uni
integer :: np, p, i, sgn, C, Cp, dd, ee, a1, a2, a3, a4
real(8) :: asymfd, asyman, trfd, tran, ae, af
np = natoms*NPPA
allocate(coor0(3,np), atom_of(np), wquad(np), fct(np), frac(np), baseat(3,natoms))
p = 0
do i = 1,natoms
   do sgn = 1,NPPA
      p = p + 1
      coor0(1,p) = atoms(i)%coor(1)*ans2bohr + 0.25d0*sgn
      coor0(2,p) = atoms(i)%coor(2)*ans2bohr - 0.15d0*sgn
      coor0(3,p) = atoms(i)%coor(3)*ans2bohr + 0.10d0*(3-sgn)
      atom_of(p) = i
   enddo
enddo
do i = 1,natoms ; baseat(:,i) = atoms(i)%coor ; enddo
do p = 1,np
   i = atom_of(p)
   fct(p) = exp(-dsqrt(sum((coor0(:,p)-baseat(:,i)*ans2bohr)**2)))
enddo
allocate(acoor(3,natoms), Rij(natoms,natoms), aij(natoms,natoms))
shift = 0.0d0
call weight_fraction_F(np, coor0, atom_of, baseat, shift, fct, acoor, Rij, aij, frac, F0)
wquad = frac
allocate(hess(natoms,3,natoms,3), hfd(natoms,3,natoms,3))
call vv10_nlc_weight_hessian(np, coor0, atom_of, wquad, fct, hess)

shift = 0.0d0
do i = 1,natoms ; shift(1,i) = 0.70d0 ; shift(2,i) = -0.30d0 ; shift(3,i) = 0.20d0 ; enddo
call weight_fraction_F(np, coor0, atom_of, baseat, shift, fct, acoor, Rij, aij, frac, uni)
print '(A,ES12.4)', " VV10 WHESS SELFTEST: |F(uniform)-F(0)| = ", dabs(uni-F0)

hfd = 0.0d0 ; xmax = 0.0d0 ; xerr = 0.0d0
do C = 1,natoms
   do ee = 1,3
      do i = 1,natoms
         do dd = 1,3
            shift = 0.0d0
            if (i .eq. C .and. dd .eq. ee) then
               shift(ee,C) = HFDTEST
               call weight_fraction_F(np, coor0, atom_of, baseat, shift, fct, acoor, Rij, aij, frac, Fp)
               shift = 0.0d0 ; shift(ee,C) = -HFDTEST
               call weight_fraction_F(np, coor0, atom_of, baseat, shift, fct, acoor, Rij, aij, frac, Fm)
               gfd = (Fp - 2.0d0*F0 + Fm)/HFDTEST**2
            else
               shift = 0.0d0 ; shift(dd,i) = HFDTEST ; shift(ee,C) = HFDTEST
               call weight_fraction_F(np, coor0, atom_of, baseat, shift, fct, acoor, Rij, aij, frac, Fpp)
               shift = 0.0d0 ; shift(dd,i) = HFDTEST ; shift(ee,C) = -HFDTEST
               call weight_fraction_F(np, coor0, atom_of, baseat, shift, fct, acoor, Rij, aij, frac, Fpm)
               shift = 0.0d0 ; shift(dd,i) = -HFDTEST ; shift(ee,C) = HFDTEST
               call weight_fraction_F(np, coor0, atom_of, baseat, shift, fct, acoor, Rij, aij, frac, Fmp)
               shift = 0.0d0 ; shift(dd,i) = -HFDTEST ; shift(ee,C) = -HFDTEST
               call weight_fraction_F(np, coor0, atom_of, baseat, shift, fct, acoor, Rij, aij, frac, Fmm)
               gfd = (Fpp - Fpm - Fmp + Fmm)/(4.0d0*HFDTEST**2)
            endif
            hfd(i,dd,C,ee) = gfd
            xerr = max(xerr, dabs(hess(i,dd,C,ee)-gfd))
            xmax = max(xmax, dabs(gfd))
         enddo
      enddo
   enddo
enddo
print '(A,ES12.4)', " VV10 WHESS SELFTEST: max|analytic - FD| = ", xerr
print '(A,ES12.4)', " VV10 WHESS SELFTEST: relative            = ", xerr/max(xmax,1.0d-300)
asymfd = 0.0d0 ; asyman = 0.0d0 ; trfd = 0.0d0 ; tran = 0.0d0
ae = 0.0d0 ; af = 0.0d0 ; a1=0;a2=0;a3=0;a4=0
do i = 1,natoms ; do dd = 1,3 ; do C = 1,natoms ; do ee = 1,3
   asymfd = max(asymfd, dabs(hfd(i,dd,C,ee)-hfd(C,ee,i,dd)))
   asyman = max(asyman, dabs(hess(i,dd,C,ee)-hess(C,ee,i,dd)))
   trfd = max(trfd, dabs(sum(hfd(i,dd,:,:))))
   tran = max(tran, dabs(sum(hess(i,dd,:,:))))
   if (dabs(hess(i,dd,C,ee)-hfd(i,dd,C,ee)) .gt. ae) then
      ae = dabs(hess(i,dd,C,ee)-hfd(i,dd,C,ee))
      af = hfd(i,dd,C,ee)
      a1=i;a2=dd;a3=C;a4=ee
   endif
enddo ; enddo ; enddo ; enddo
print '(A,2ES12.4)', " VV10 WHESS SELFTEST: asym FD / analytic = ", asymfd, asyman
print '(A,2ES12.4)', " VV10 WHESS SELFTEST: transl FD / analytic = ", trfd, tran
print '(A,4I4,2ES16.6)', " VV10 WHESS SELFTEST: worst (i,dd,C,ee) analytic/FD =", a1, a2, a3, a4, &
      hess(a1,a2,a3,a4), af
deallocate(coor0,atom_of,wquad,fct,frac,baseat,acoor,Rij,aij,hess,hfd)
end subroutine vv10_nlc_weight_hessian_selftest

subroutine weight_fraction_dummy(np, coor, atom_of, acoor, Rij, aij, fct, wq)
use MOL_info
implicit none
INCLUDE 'parameter.h'
integer,intent(in) :: np
real(8),intent(in) :: coor(3,*)
integer,intent(in) :: atom_of(*)
real(8),intent(in) :: acoor(3,natoms), Rij(natoms,natoms), aij(natoms,natoms), fct(*)
real(8),intent(out) :: wq(*)
call becke_fractions(np, coor, atom_of, acoor, Rij, aij, wq)
end subroutine weight_fraction_dummy

subroutine spatial_sort_grid(n)
use GRID_info, only: Grid, Grids
implicit none
interface
   recursive subroutine mergesort_morton(key, idx, key_tmp, idx_tmp, lo, hi)
   integer(8),intent(inout) :: key(:)
   integer,intent(inout) :: idx(:)
   integer(8),intent(inout) :: key_tmp(:)
   integer,intent(inout) :: idx_tmp(:)
   integer,intent(in) :: lo,hi
   end subroutine mergesort_morton
end interface
integer,intent(in) :: n
integer(8),allocatable :: morton(:)
integer,allocatable :: idx(:),idx_tmp(:)
integer(8),allocatable :: morton_tmp(:)
type(Grid),allocatable :: Grids_sorted(:)
real(8) :: xmin,xmax,ymin,ymax,zmin,zmax
integer(8) :: qx,qy,qz
integer,parameter :: QBITS = 20
integer(8),parameter :: QMAX = 2_8**QBITS - 1
integer :: i,b

allocate(morton(n),idx(n))
xmin = minval(Grids(1:n)%coor(1)); xmax = maxval(Grids(1:n)%coor(1))
ymin = minval(Grids(1:n)%coor(2)); ymax = maxval(Grids(1:n)%coor(2))
zmin = minval(Grids(1:n)%coor(3)); zmax = maxval(Grids(1:n)%coor(3))
!$omp parallel do private(i,qx,qy,qz,b)
do i = 1,n
   if (xmax .gt. xmin) then
      qx = int((Grids(i)%coor(1)-xmin)/(xmax-xmin) * QMAX, 8)
   else
      qx = 0_8
   endif
   if (ymax .gt. ymin) then
      qy = int((Grids(i)%coor(2)-ymin)/(ymax-ymin) * QMAX, 8)
   else
      qy = 0_8
   endif
   if (zmax .gt. zmin) then
      qz = int((Grids(i)%coor(3)-zmin)/(zmax-zmin) * QMAX, 8)
   else
      qz = 0_8
   endif
   morton(i) = 0_8
   do b = 0,QBITS-1
      if (btest(qx,b)) morton(i) = ibset(morton(i), 3*b)
      if (btest(qy,b)) morton(i) = ibset(morton(i), 3*b+1)
      if (btest(qz,b)) morton(i) = ibset(morton(i), 3*b+2)
   enddo
   idx(i) = i
enddo
!$omp end parallel do

allocate(morton_tmp(n),idx_tmp(n))
call mergesort_morton(morton, idx, morton_tmp, idx_tmp, 1, n)
deallocate(morton_tmp,idx_tmp,morton)

allocate(Grids_sorted(n))
do i = 1,n
   Grids_sorted(i) = Grids(idx(i))
enddo
Grids(1:n) = Grids_sorted(1:n)
deallocate(Grids_sorted,idx)
end subroutine spatial_sort_grid

recursive subroutine mergesort_morton(key, idx, key_tmp, idx_tmp, lo, hi)
implicit none
integer(8),intent(inout) :: key(:)
integer,intent(inout) :: idx(:)
integer(8),intent(inout) :: key_tmp(:)
integer,intent(inout) :: idx_tmp(:)
integer,intent(in) :: lo,hi
integer :: mid,i,j,k

if (hi .le. lo) return
mid = (lo+hi)/2
call mergesort_morton(key, idx, key_tmp, idx_tmp, lo, mid)
call mergesort_morton(key, idx, key_tmp, idx_tmp, mid+1, hi)

i = lo; j = mid+1; k = lo
do while (i .le. mid .and. j .le. hi)
   if (key(i) .le. key(j)) then
      key_tmp(k) = key(i); idx_tmp(k) = idx(i); i = i+1
   else
      key_tmp(k) = key(j); idx_tmp(k) = idx(j); j = j+1
   endif
   k = k+1
enddo
do while (i .le. mid)
   key_tmp(k) = key(i); idx_tmp(k) = idx(i); i = i+1; k = k+1
enddo
do while (j .le. hi)
   key_tmp(k) = key(j); idx_tmp(k) = idx(j); j = j+1; k = k+1
enddo
key(lo:hi) = key_tmp(lo:hi)
idx(lo:hi) = idx_tmp(lo:hi)
end subroutine mergesort_morton

subroutine gridgen_count_points(totGrid, grdRec)
use MOL_info
use GRID_info, only: xcgrid_level, xcgrid_m3_radial, xcgrid_prune_angular_dmin, &
                     xcgrid_dmin_shell, xcgrid_prune_angular, xcgrid_ang_cap, &
                     xcgrid_prune_sphpot_zone, xcgrid_use_zone_table, &
                     xcgrid_zone_calibrated_for, xcgrid_atom_sphpot, &
                     xcgrid_radpot_ladder, xcgrid_radpot_theory, &
                     xcgrid_use_dmin_table, &
                     xcgrid_lebedev_floor_to_supported, &
                     XCGRID_M3_ANGGRID, XCGRID_M3_RSCALE, XCGRID_M3_NRAD, &
                     xcgrid_radpot_scale, xcgrid_radpot_abs, &
                     xcgrid_radpot_rowscale, xcgrid_radpot_rowscale_h, &
                     xcgrid_radpot_rowscale_z, xcgrid_theory_rowscale, &
                     xcgrid_theory_anggrid, xcgrid_dump_shells, &
                     force_dense, force_dense_mgga, XCGRID_FINE, XCGRID_COARSE
implicit none
INCLUDE 'parameter.h'
integer,intent(out) :: totGrid
integer,allocatable,intent(out) :: grdRec(:,:)
integer :: iatm, jatm, radpot, sphpot, i, row, nr_quarter, acap
real(8) :: radr, radw, d_min, ratio
real(8),allocatable :: Rij(:,:)

allocate(Rij(natoms,natoms))
Rij = 0.0d0
do iatm = 1,natoms
   do jatm = 1,natoms
      if (iatm .eq. jatm) cycle
      Rij(iatm,jatm) = dsqrt(sum((atoms(iatm)%coor*ans2bohr - atoms(jatm)%coor*ans2bohr)**2))
   enddo
enddo

totGrid = 0
allocate(grdRec(natoms,2))
do iatm = 1,natoms
   select case (int(atoms(iatm)%charge))
   case (:2);    row = 1
   case (3:10);  row = 2
   case (11:18); row = 3
   case (19:36); row = 4
   case (37:54); row = 5
   case (55:86); row = 6
   case default; row = 7
   end select
   if (xcgrid_radpot_rowscale_z(max(1,min(103,int(atoms(iatm)%charge)))) > 0.0d0) then
      radpot = max(10, nint(XCGRID_M3_NRAD(row) * &
               xcgrid_radpot_rowscale_z(max(1,min(103,int(atoms(iatm)%charge))))))
   else if (xcgrid_theory_rowscale(row) > 0.0d0) then
      radpot = xcgrid_radpot_theory(row)
   else if (row .eq. 1 .and. xcgrid_radpot_rowscale_h > 0.0d0) then
      radpot = max(10, nint(XCGRID_M3_NRAD(row) * xcgrid_radpot_rowscale_h))
   else if (xcgrid_radpot_rowscale > 0.0d0) then
      radpot = max(10, nint(XCGRID_M3_NRAD(row) * xcgrid_radpot_rowscale))
   else if (xcgrid_radpot_abs > 0) then
      radpot = max(10, xcgrid_radpot_abs)
   else
      radpot = xcgrid_radpot_ladder(row)
   endif
   sphpot  = XCGRID_M3_ANGGRID(xcgrid_level)
   if (force_dense) then
      radpot = max(radpot, 99)
      sphpot = max(sphpot, 7)
   endif
   grdRec(iatm,1) = radpot
   grdRec(iatm,2) = sphpot
   nr_quarter = min(row, 3)
   acap = xcgrid_ang_cap(atoms(iatm)%npShell, atoms(iatm)%ndShell, &
                         atoms(iatm)%nfShell, atoms(iatm)%ngShell)
   if (force_dense) acap = 100000
   do i = 1,radpot
      call xcgrid_m3_radial(int(atoms(iatm)%charge), i, radpot, radr, radw)
      ratio = radr / (covrad(atoms(iatm)%charge)*ans2bohr)
      d_min = 0.0d0
      if (xcgrid_use_dmin_table .and. natoms .gt. 1) &
         call xcgrid_dmin_shell(radr, Rij(iatm,:), iatm, natoms, d_min)
      totGrid = totGrid + xcgrid_atom_sphpot(sphpot, xcgrid_theory_anggrid(row), &
                     ratio, nr_quarter, int(atoms(iatm)%charge), acap, &
                     xcgrid_use_dmin_table .and. natoms .gt. 1, d_min)
   enddo
enddo
deallocate(Rij)
end subroutine gridgen_count_points
