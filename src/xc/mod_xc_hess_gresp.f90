! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! Grid response of the semilocal XC Hessian, closed and open shell, LDA, GGA

module mod_xc_hess_gresp
use MOL_info
use GRID_info
use mod_xc_hess, only: build_shell_tables, xc_blk_shells, xc_blk_ao, xc_blk_ao3c, xc_blk_compress, xc_kern_u, &
                       xc_dy_u, xc_dv_u, nsh, nbf, bf_atom
use mod_xc, only: xc_eval, xc_uses_tau
use mod_vv10_hess, only: split_box
use omp_lib
implicit none
INCLUDE 'parameter.h'
private
public :: xc_gresp_hessian, xc_gresp_fock, xc_gresp_selftest, xc_gresp_active

integer,parameter :: NB = 128
integer,parameter :: NSLICE = 8192
real(8),parameter :: WCUT = 1.0d-14
real(8),save :: RTHR = 1.0d-10
real(8),save :: VTHR = 1.0d-8

integer,save :: npt = 0, nch = 0
integer,allocatable,save :: c0(:), cn(:), cown(:), own(:)
real(8),allocatable,save :: cx(:,:), cw(:)

type :: pt_t
   integer :: ng, ns, o, i0, nsr = 0
   integer,allocatable :: gidx(:), gid0(:)
   real(8),allocatable :: X0(:,:), X1(:,:,:), X2(:,:,:), D0(:,:,:), D1(:,:,:,:), D2(:,:,:,:)
   real(8),allocatable :: e(:), de(:,:), fr(:,:), g(:,:,:), ft(:,:)
   real(8),allocatable :: A(:,:,:), B(:,:,:,:), T(:,:,:)
end type pt_t
type :: fk_t
   integer :: ng = 0, ns = 0, o = 0, i0 = 0
   integer,allocatable :: gidx(:)
   integer :: nq = 0
   real(4),allocatable :: XL(:,:,:), S(:,:,:)
   real(8),allocatable :: OL(:,:,:)
   real(8),allocatable :: smax(:)
end type fk_t

interface
   subroutine vv10_nlc_weight_gradient(np, coor, atom_of, nper, rho, eps, wquad, beta_v, gv_wt, dwdr_out, treutler_aij)
   integer,intent(in) :: np, nper
   real(8),intent(in) :: coor(3,np)
   integer,intent(in) :: atom_of(np)
   real(8),intent(in) :: rho(np), eps(np), wquad(np), beta_v
   real(8),intent(out) :: gv_wt(*)
   real(8),optional,intent(out) :: dwdr_out(*)
   logical,optional,intent(in) :: treutler_aij
   end subroutine vv10_nlc_weight_gradient
   subroutine vv10_nlc_weight_hessian(np, coor, atom_of, wquad, fct, hess_out)
   integer,intent(in) :: np
   real(8),intent(in) :: coor(3,np)
   integer,intent(in) :: atom_of(np)
   real(8),intent(in) :: wquad(np), fct(np)
   real(8),intent(out) :: hess_out(*)
   end subroutine vv10_nlc_weight_hessian
   subroutine gridgen(info)
   integer :: info
   end subroutine gridgen
   subroutine openblas_set_num_threads(num_threads) bind(c, name="openblas_set_num_threads")
   use iso_c_binding, only: c_int
   integer(c_int),value :: num_threads
   end subroutine openblas_set_num_threads
end interface

contains

logical function xc_gresp_active()
xc_gresp_active = natoms .gt. 1 .and. allocated(Grids)
if (xc_gresp_active) xc_gresp_active = maxval(Grids(1:ngrids)%owner) .gt. 0
end function xc_gresp_active

subroutine points_setup()
integer,allocatable :: idx(:), st(:), en(:), cnt(:), fil(:)
real(8),allocatable :: gc(:,:)
integer :: i, a, n, k, i0
call build_shell_tables()
if (allocated(c0)) deallocate(c0, cn, cown, own, cx, cw)
allocate(idx(ngrids), st(ngrids), en(ngrids), gc(3,ngrids), cnt(natoms), fil(natoms))
cnt = 0
do i = 1,ngrids
   gc(:,i) = Grids(i)%coor
   if (Grids(i)%owner .gt. 0 .and. abs(Grids(i)%weight) .gt. WCUT) cnt(Grids(i)%owner) = cnt(Grids(i)%owner) + 1
enddo
fil(1) = 0
do a = 2,natoms
   fil(a) = fil(a-1) + cnt(a-1)
enddo
do i = 1,ngrids
   a = Grids(i)%owner
   if (a .le. 0 .or. abs(Grids(i)%weight) .le. WCUT) cycle
   fil(a) = fil(a) + 1
   idx(fil(a)) = i
enddo
n = 0 ; nch = 0
do a = 1,natoms
   i0 = n
   n = n + cnt(a)
   call split_box(gc, idx, i0+1, n, nch, st, en)
enddo
npt = n
allocate(c0(nch), cn(nch), cown(nch), own(npt), cx(3,npt), cw(npt))
do k = 1,nch
   c0(k) = st(k) - 1 ; cn(k) = en(k) - st(k) + 1 ; cown(k) = Grids(idx(st(k)))%owner
enddo
do i = 1,npt
   cx(:,i) = Grids(idx(i))%coor ; cw(i) = Grids(idx(i))%weight ; own(i) = Grids(idx(i))%owner
enddo
deallocate(idx, st, en, gc, cnt, fil)
end subroutine points_setup

subroutine points_clear()
if (allocated(c0)) deallocate(c0, cn, cown, own, cx, cw)
npt = 0 ; nch = 0
end subroutine points_clear

subroutine chunk_eval(nC, nsp, P, ic, p1)
integer,intent(in) :: nC, nsp, ic
real(8),intent(in) :: P(nC,nC,nsp)
type(pt_t),intent(inout) :: p1
real(8),allocatable :: X0r(:,:), X1r(:,:,:), X2r(:,:,:,:), Pl(:,:), v0(:), v1(:), v2(:)
integer :: gidx(nbf), sl(nsh), n, ns, nsr, nsl, i0, s, k, m, c, d, u
real(8) :: r(2), ga(3,2), ta(2), dr(3,2), dg(3,3,2), dt(3,2), fr(2), fs(3), ft(2), K7(7,7), dY(7), dF(7)
real(8) :: ex1(1), ec1(1), sa(1), sb(1), sab(1), st(1), r1(1), r2(1), t1(1), t2(1), w1(1), w2(1), w3(1), w4(1), w5(1), w6(1), w7(1)
real(8) :: w8(1), w9(1)
integer,parameter :: U2(3,3) = reshape((/1,2,3,2,4,5,3,5,6/),(/3,3/))
logical :: mg
mg = xc_uses_tau()
n = cn(ic) ; i0 = c0(ic)
p1%ng = n ; p1%i0 = i0 ; p1%o = cown(ic)
call xc_blk_shells(n, cx(1,i0+1), nsr, gidx, nsl, sl)
ns = 0
if (nsr .gt. 0) then
   allocate(X0r(nsr,n), X1r(nsr,3,n), X2r(nsr,3,3,n), v0(nsr*n), v1(3*nsr*n), v2(9*nsr*n))
   p1%nsr = nsr
   allocate(p1%gid0(nsr))
   p1%gid0 = gidx(1:nsr)
   call xc_blk_ao(n, cx(1,i0+1), nsr, nsl, sl, X0r, X1r, X2r)
   call xc_blk_compress(n, nsr, X0r, X1r, X2r, .true., gidx, VTHR, ns, v0, v1, v2)
endif
p1%ns = ns
allocate(p1%gidx(ns), p1%X0(ns,n), p1%X1(ns,n,3), p1%X2(ns,n,6), p1%D0(ns,n,nsp), p1%D1(ns,n,3,nsp), p1%D2(ns,n,6,nsp))
allocate(p1%e(n), p1%de(3,n), p1%fr(n,nsp), p1%g(3,n,nsp), p1%ft(n,nsp), p1%A(3,n,nsp), p1%B(3,3,n,nsp), p1%T(3,n,nsp))
p1%e = 0.0d0 ; p1%de = 0.0d0 ; p1%fr = 0.0d0 ; p1%g = 0.0d0 ; p1%ft = 0.0d0 ; p1%A = 0.0d0 ; p1%B = 0.0d0 ; p1%T = 0.0d0
if (ns .eq. 0) return
p1%gidx = gidx(1:ns)
allocate(Pl(ns,ns))
do k = 1,n
   p1%X0(:,k) = v0((k-1)*ns+1:k*ns)
   do d = 1,3
      p1%X1(:,k,d) = v1((k-1)*3*ns+(d-1)*ns+1:(k-1)*3*ns+d*ns)
      do c = d,3
         p1%X2(:,k,U2(c,d)) = v2((k-1)*9*ns+((d-1)*3+c-1)*ns+1:(k-1)*9*ns+((d-1)*3+c)*ns)
      enddo
   enddo
enddo
deallocate(X0r, X1r, X2r, v0, v1, v2)
do s = 1,nsp
   do m = 1,ns
      Pl(:,m) = P(gidx(1:ns),gidx(m),s)
   enddo
   call dgemm('N','N',ns,n,ns,1.0d0,Pl,ns,p1%X0,ns,0.0d0,p1%D0(1,1,s),ns)
   call dgemm('N','N',ns,3*n,ns,1.0d0,Pl,ns,p1%X1,ns,0.0d0,p1%D1(1,1,1,s),ns)
   call dgemm('N','N',ns,6*n,ns,1.0d0,Pl,ns,p1%X2,ns,0.0d0,p1%D2(1,1,1,s),ns)
enddo
do k = 1,n
   do s = 1,nsp
      r(s) = dot_product(p1%X0(:,k), p1%D0(:,k,s))
      ta(s) = 0.0d0
      do d = 1,3
         ga(d,s) = 2.0d0*dot_product(p1%X1(:,k,d), p1%D0(:,k,s))
         dr(d,s) = ga(d,s)
         if (mg) ta(s) = ta(s) + 0.5d0*dot_product(p1%X1(:,k,d), p1%D1(:,k,d,s))
      enddo
      do c = 1,3
         dt(c,s) = 0.0d0
         do d = 1,3
            u = U2(c,d)
            dg(d,c,s) = 2.0d0*(dot_product(p1%X2(:,k,u), p1%D0(:,k,s)) + dot_product(p1%X1(:,k,d), p1%D1(:,k,c,s)))
            if (mg) dt(c,s) = dt(c,s) + dot_product(p1%X2(:,k,u), p1%D1(:,k,d,s))
         enddo
      enddo
   enddo
   if (nsp .eq. 1) then
      r(2) = r(1) ; ga(:,2) = ga(:,1) ; ta(2) = ta(1) ; dr(:,2) = dr(:,1) ; dg(:,:,2) = dg(:,:,1) ; dt(:,2) = dt(:,1)
   endif
   if (r(1)+r(2) .lt. 1.0d-15) cycle
   call xc_kern_u(mg, r(1), r(2), ga(1,1), ga(1,2), ta(1), ta(2), fr, fs, ft, K7)
   r1 = r(1) ; r2 = r(2) ; t1 = ta(1) ; t2 = ta(2)
   sa = sum(ga(:,1)**2) ; sb = sum(ga(:,2)**2) ; sab = sum(ga(:,1)*ga(:,2)) ; st = sa + sb + 2.0d0*sab
   if (mg) then
      call xc_eval(2,0,1,r1,r2,sa,sb,sab,st,ex1,ec1,w1,w2,w3,w4,w5,w6,w7,t1,t2,w8,w9)
   else
      call xc_eval(2,0,1,r1,r2,sa,sb,sab,st,ex1,ec1,w1,w2,w3,w4,w5,w6,w7)
   endif
   p1%e(k) = ex1(1) + ec1(1)
   p1%fr(k,1) = fr(1) ; p1%ft(k,1) = ft(1) ; p1%g(:,k,1) = 2.0d0*fs(1)*ga(:,1) + fs(2)*ga(:,2)
   if (nsp .eq. 2) then
      p1%fr(k,2) = fr(2) ; p1%ft(k,2) = ft(2) ; p1%g(:,k,2) = 2.0d0*fs(3)*ga(:,2) + fs(2)*ga(:,1)
   endif
   do c = 1,3
      call xc_dy_u(ga(1,1), ga(1,2), dr(c,1), dr(c,2), dg(1,c,1), dg(1,c,2), dt(c,1), dt(c,2), dY)
      dF = matmul(K7, dY)
      block
         real(8) :: Aa, Ab, Ba(3), Bb(3)
         call xc_dv_u(fs, ga(1,1), ga(1,2), dF, dg(1,c,1), dg(1,c,2), Aa, Ab, Ba, Bb)
         p1%A(c,k,1) = Aa ; p1%B(:,c,k,1) = Ba ; p1%T(c,k,1) = dF(6)
         if (nsp .eq. 2) then
            p1%A(c,k,2) = Ab ; p1%B(:,c,k,2) = Bb ; p1%T(c,k,2) = dF(7)
         endif
      end block
      do s = 1,2
         p1%de(c,k) = p1%de(c,k) + fr(s)*dr(c,s) + ft(s)*dt(c,s)
      enddo
      p1%de(c,k) = p1%de(c,k) + dY(3)*fs(1) + dY(4)*fs(2) + dY(5)*fs(3)
   enddo
enddo
deallocate(Pl)
end subroutine chunk_eval

subroutine chunk_free(p1)
type(pt_t),intent(inout) :: p1
if (allocated(p1%gidx)) deallocate(p1%gidx, p1%X0, p1%X1, p1%X2, p1%D0, p1%D1, p1%D2, p1%e, p1%de, p1%fr, p1%g, p1%ft, &
                                   p1%A, p1%B, p1%T)
if (allocated(p1%gid0)) deallocate(p1%gid0)
end subroutine chunk_free

subroutine chunk_rows(ns, gidx, o, nl, latom, ar0, ar1)
integer,intent(in) :: ns, gidx(ns), o
integer,intent(out) :: nl, latom(natoms+1), ar0(natoms+1), ar1(natoms+1)
integer :: m, a, last
nl = 0 ; last = 0
do m = 1,ns
   a = bf_atom(gidx(m))
   if (a .ne. last .and. a .ne. o) then
      nl = nl + 1
      latom(nl) = a ; ar0(nl) = m
   endif
   if (a .ne. o) ar1(nl) = m
   last = a
enddo
latom(nl+1) = o
end subroutine chunk_rows

subroutine weights_slice(i0, n, dw)
integer,intent(in) :: i0, n
real(8),intent(out) :: dw(3,natoms,n)
real(8),allocatable :: gv(:,:), z1(:)
allocate(gv(natoms,3), z1(n))
z1 = 0.0d0
call vv10_nlc_weight_gradient(n, cx(1,i0+1), own(i0+1), 0, z1, z1, cw(i0+1), 0.0d0, gv, dw, treutler_aij=xcgrid_use_treutler_aij)
deallocate(gv, z1)
end subroutine weights_slice

subroutine slice_end(ic0, ic1)
integer,intent(in) :: ic0
integer,intent(out) :: ic1
ic1 = ic0
do while (ic1 .lt. nch)
   if (c0(ic1+1) + cn(ic1+1) - c0(ic0) .gt. NSLICE) exit
   ic1 = ic1 + 1
enddo
end subroutine slice_end

subroutine xc_gresp_hessian(nC, nsp, P, d2E)
integer,intent(in) :: nC, nsp
real(8),intent(in) :: P(nC,nC,nsp)
real(8),intent(inout) :: d2E(3,natoms,3,natoms)
real(8),allocatable :: H(:,:,:,:), dw(:,:,:), ee(:), hw(:,:,:,:)
integer :: ic0, ic1, t, a, b, c, d, n, i0
real(8) :: t0, t1
logical :: sv
if (.not. xc_gresp_active()) return
t0 = omp_get_wtime()
call points_setup()
call openblas_set_num_threads(1)
allocate(H(3,natoms,3,natoms), ee(npt))
H = 0.0d0
ic0 = 1
do while (ic0 .le. nch)
   call slice_end(ic0, ic1)
   i0 = c0(ic0) ; n = c0(ic1) + cn(ic1) - i0
   allocate(dw(3,natoms,n))
   call weights_slice(i0, n, dw)
   !$omp parallel default(shared) private(t)
   block
      real(8),allocatable :: hl(:,:,:,:)
      integer :: ic
      allocate(hl(3,natoms,3,natoms))
      hl = 0.0d0
      !$omp do schedule(static,1)
      do ic = ic0,ic1
         call hess_chunk(nC, nsp, P, ic, dw(1,1,c0(ic)-i0+1), ee, hl)
      enddo
      !$omp end do
      do t = 0,omp_get_num_threads()-1
         !$omp barrier
         if (omp_get_thread_num() .eq. t) H = H + hl
      enddo
      deallocate(hl)
   end block
   !$omp end parallel
   deallocate(dw)
   ic0 = ic1 + 1
enddo
t1 = omp_get_wtime()
allocate(hw(natoms,3,natoms,3))
sv = cosx_becke_treutler
cosx_becke_treutler = xcgrid_use_treutler_aij
call vv10_nlc_weight_hessian(npt, cx, own, cw, ee, hw)
cosx_becke_treutler = sv
do b = 1,natoms
   do d = 1,3
      do a = 1,natoms
         do c = 1,3
            H(c,a,d,b) = H(c,a,d,b) + hw(a,c,b,d)
         enddo
      enddo
   enddo
enddo
do a = 1,natoms
   H(:,a,:,a) = 0.0d0
   do b = 1,natoms
      if (b .ne. a) H(:,a,:,a) = H(:,a,:,a) - H(:,a,:,b)
   enddo
enddo
d2E = d2E + H
if (engine_verbose .ge. 2) print '(A,I0,A,2F9.2)', ' XC Hessian grid response: points ', npt, &
   '  s density terms / weights'' second derivatives', t1-t0, omp_get_wtime()-t1
deallocate(H, ee, hw)
call points_clear()
end subroutine xc_gresp_hessian

subroutine hess_chunk(nC, nsp, P, ic, dw, ee, H)
integer,intent(in) :: nC, nsp, ic
real(8),intent(in) :: P(nC,nC,nsp), dw(3,natoms,*)
real(8),intent(inout) :: ee(*), H(3,natoms,3,natoms)
type(pt_t) :: p1
integer,allocatable :: latom(:), ar0(:), ar1(:), sl(:), gi(:)
real(8),allocatable :: T3(:,:,:), X3(:,:,:), ey(:,:,:), M1(:,:), T3r(:,:,:), X3r(:,:,:)
integer :: n, ns, nl, k, m, s, la, c, e, d, a, o, nsl, nn, mm
real(8) :: fac, w, gg(3,3), z, q1(3), q2(3,3), q0, b1
integer,parameter :: U2(3,3) = reshape((/1,2,3,2,4,5,3,5,6/),(/3,3/))
call chunk_eval(nC, nsp, P, ic, p1)
n = p1%ng ; ns = p1%ns ; o = p1%o
do k = 1,n
   ee(p1%i0+k) = p1%e(k)
enddo
if (ns .gt. 0) then
fac = merge(2.0d0, 1.0d0, nsp .eq. 1)
allocate(latom(natoms+1), ar0(natoms+1), ar1(natoms+1), T3(ns,3,n), X3(ns,6,n), ey(n,3,natoms+1), sl(nsh), gi(nbf))
call chunk_rows(ns, p1%gidx, o, nl, latom, ar0, ar1)
call xc_blk_shells(n, cx(1,p1%i0+1), nn, gi, nsl, sl)
allocate(T3r(nn,3,n), X3r(nn,6,n))
do k = 1,n
   do d = 1,3
      do m = 1,ns
         z = 0.0d0
         do s = 1,nsp
            z = z + p1%g(d,k,s)*p1%D0(m,k,s) + 0.5d0*p1%ft(k,s)*p1%D1(m,k,d,s)
         enddo
         T3(m,d,k) = z
      enddo
   enddo
enddo
T3r = 0.0d0
mm = 0
do m = 1,nn
   if (mm .ge. ns) exit
   if (p1%gid0(m) .ne. p1%gidx(mm+1)) cycle
   mm = mm + 1
   T3r(m,:,:) = T3(mm,:,:)
enddo
call xc_blk_ao3c(n, cx(1,p1%i0+1), nn, nsl, sl, T3r, X3r)
mm = 0
do m = 1,nn
   if (mm .ge. ns) exit
   if (p1%gid0(m) .ne. p1%gidx(mm+1)) cycle
   mm = mm + 1
   X3(mm,:,:) = X3r(m,:,:)
enddo
deallocate(T3r, X3r)
ey = 0.0d0
do la = 1,nl
   gg = 0.0d0
   do k = 1,n
      w = cw(p1%i0+k)
      do s = 1,nsp
         do m = ar0(la),ar1(la)
            q0 = p1%fr(k,s)*p1%D0(m,k,s) + p1%g(1,k,s)*p1%D1(m,k,1,s) + p1%g(2,k,s)*p1%D1(m,k,2,s) + p1%g(3,k,s)*p1%D1(m,k,3,s)
            do d = 1,3
               q1(d) = p1%g(d,k,s)*p1%D0(m,k,s) + 0.5d0*p1%ft(k,s)*p1%D1(m,k,d,s)
            enddo
            do e = 1,3
               ey(k,e,la) = ey(k,e,la) - 2.0d0*fac*( p1%X1(m,k,e)*q0 + p1%X2(m,k,U2(1,e))*q1(1) &
                                      + p1%X2(m,k,U2(2,e))*q1(2) + p1%X2(m,k,U2(3,e))*q1(3) )
            enddo
            do c = 1,3
               b1 = p1%A(c,k,s)*p1%D0(m,k,s) + p1%fr(k,s)*p1%D1(m,k,c,s)
               do d = 1,3
                  b1 = b1 + p1%B(d,c,k,s)*p1%D1(m,k,d,s) + p1%g(d,k,s)*p1%D2(m,k,U2(d,c),s)
                  q2(d,c) = p1%B(d,c,k,s)*p1%D0(m,k,s) + p1%g(d,k,s)*p1%D1(m,k,c,s) &
                          + 0.5d0*p1%T(c,k,s)*p1%D1(m,k,d,s) + 0.5d0*p1%ft(k,s)*p1%D2(m,k,U2(d,c),s)
               enddo
               do e = 1,3
                  z = p1%X1(m,k,e)*b1 + p1%X2(m,k,U2(e,c))*q0
                  do d = 1,3
                     z = z + p1%X2(m,k,U2(d,e))*q2(d,c)
                  enddo
                  gg(c,e) = gg(c,e) - 2.0d0*fac*w*z
               enddo
            enddo
         enddo
      enddo
      do m = ar0(la),ar1(la)
         do e = 1,3
            do c = 1,3
               gg(c,e) = gg(c,e) - 2.0d0*fac*w*X3(m,U2(c,e),k)
            enddo
         enddo
      enddo
   enddo
   a = latom(la)
   H(:,o,:,a) = H(:,o,:,a) + gg
   H(:,a,:,o) = H(:,a,:,o) + transpose(gg)
   ey(:,:,nl+1) = ey(:,:,nl+1) - ey(:,:,la)
enddo
allocate(M1(3*natoms,3*(nl+1)))
call dgemm('N','N',3*natoms,3*(nl+1),n,1.0d0,dw,3*natoms,ey,n,0.0d0,M1,3*natoms)
do la = 1,nl+1
   a = latom(la)
   do e = 1,3
      do m = 1,natoms
         do c = 1,3
            z = M1(3*(m-1)+c, 3*(la-1)+e)
            H(c,m,e,a) = H(c,m,e,a) + z
            H(e,a,c,m) = H(e,a,c,m) + z
         enddo
      enddo
   enddo
enddo
deallocate(latom, ar0, ar1, T3, X3, ey, M1, sl, gi)
endif
call chunk_free(p1)
end subroutine hess_chunk

subroutine xc_gresp_fock(nC, nsp, P, noa, Ca, VCa, nob, Cb, VCb)
integer,intent(in) :: nC, nsp, noa
real(8),intent(in) :: P(nC,nC,nsp), Ca(nC,noa)
real(8),intent(inout) :: VCa(nC,noa,3,natoms)
integer,intent(in),optional :: nob
real(8),intent(in),optional :: Cb(nC,*)
real(8),intent(inout),optional :: VCb(nC,*)
type(fk_t),allocatable :: fa(:), fb(:)
real(8),allocatable :: dw(:,:,:)
integer :: ic0, ic1, ic, n, i0, y
real(8) :: t0
logical :: two
if (.not. xc_gresp_active()) return
t0 = omp_get_wtime()
two = .false.
if (present(nob)) two = nob .gt. 0 .and. nsp .eq. 2
call points_setup()
call openblas_set_num_threads(1)
ic0 = 1
do while (ic0 .le. nch)
   call slice_end(ic0, ic1)
   i0 = c0(ic0) ; n = c0(ic1) + cn(ic1) - i0
   allocate(dw(3,natoms,n), fa(ic1-ic0+1), fb(ic1-ic0+1))
   call weights_slice(i0, n, dw)
   !$omp parallel do schedule(dynamic) private(ic)
   do ic = ic0,ic1
      block
         type(pt_t) :: p1
         call chunk_eval(nC, nsp, P, ic, p1)
         if (p1%ns .gt. 0) then
            call fock_prep(nC, 1, noa, Ca, p1, fa(ic-ic0+1))
            if (two) call fock_prep(nC, 2, nob, Cb, p1, fb(ic-ic0+1))
         endif
         call chunk_free(p1)
      end block
   enddo
   !$omp end parallel do
   !$omp parallel do schedule(dynamic) private(ic,y)
   do y = 1,3*natoms
      do ic = ic0,ic1
         if (fa(ic-ic0+1)%ns .gt. 0) call fock_add(nC, noa, fa(ic-ic0+1), y, dw(1,1,c0(ic)-i0+1), VCa(1,1,1,1))
         if (two) then
            if (fb(ic-ic0+1)%ns .gt. 0) call fock_add(nC, nob, fb(ic-ic0+1), y, dw(1,1,c0(ic)-i0+1), VCb(1,1))
         endif
      enddo
   enddo
   !$omp end parallel do
   deallocate(dw, fa, fb)
   ic0 = ic1 + 1
enddo
if (engine_verbose .ge. 2) print '(A,F9.2)', ' XC dV/dR C grid response (s): ', omp_get_wtime()-t0
call points_clear()
end subroutine xc_gresp_fock

subroutine fock_prep(nC, s, no, Co, p1, f)
integer,intent(in) :: nC, s, no
real(8),intent(in) :: Co(nC,no)
type(pt_t),intent(in) :: p1
type(fk_t),intent(inout) :: f
real(8),allocatable :: Cl(:,:), psi(:,:), dp(:,:,:), d2p(:,:,:), LL(:,:,:), RR(:,:,:)
integer :: n, ns, i, k, d, c, m
real(8) :: w, z, fr4, ft4, g4(3), A4, T4, B4(3)
logical :: mg
integer,parameter :: U2(3,3) = reshape((/1,2,3,2,4,5,3,5,6/),(/3,3/))
mg = xc_uses_tau()
n = p1%ng ; ns = p1%ns
f%ng = n ; f%ns = ns ; f%o = p1%o ; f%i0 = p1%i0
allocate(Cl(ns,no), psi(n,no), dp(n,no,3), d2p(n,no,6), LL(ns,n,7), RR(n,7,no))
allocate(f%gidx(ns), f%OL(ns,no,3), f%smax(n))
f%gidx = p1%gidx
do i = 1,no
   Cl(:,i) = Co(p1%gidx,i)
enddo
call dgemm('T','N',n,no,ns,1.0d0,p1%X0,ns,Cl,ns,0.0d0,psi,n)
do d = 1,3
   call dgemm('T','N',n,no,ns,1.0d0,p1%X1(1,1,d),ns,Cl,ns,0.0d0,dp(1,1,d),n)
enddo
do d = 1,6
   call dgemm('T','N',n,no,ns,1.0d0,p1%X2(1,1,d),ns,Cl,ns,0.0d0,d2p(1,1,d),n)
enddo
LL(:,:,1) = p1%X0 ; LL(:,:,2:4) = p1%X1
do c = 1,3
   do d = 1,3
      LL(:,:,4+d) = p1%X2(:,:,U2(d,c))
   enddo
   do i = 1,no
      do k = 1,n
         w = cw(p1%i0+k)
         fr4 = p1%fr(k,s) ; ft4 = p1%ft(k,s) ; g4 = p1%g(:,k,s)
         A4 = p1%A(c,k,s) ; T4 = p1%T(c,k,s) ; B4 = p1%B(:,c,k,s)
         z = A4*psi(k,i) + fr4*dp(k,i,c)
         do d = 1,3
            z = z + B4(d)*dp(k,i,d) + g4(d)*d2p(k,i,U2(d,c))
            RR(k,1+d,i) = w*( B4(d)*psi(k,i) + 0.5d0*T4*dp(k,i,d) + g4(d)*dp(k,i,c) + 0.5d0*ft4*d2p(k,i,U2(d,c)) )
            RR(k,4+d,i) = w*( g4(d)*psi(k,i) + 0.5d0*ft4*dp(k,i,d) )
         enddo
         RR(k,1,i) = w*z
         RR(k,1+c,i) = RR(k,1+c,i) + w*( fr4*psi(k,i) + g4(1)*dp(k,i,1) + g4(2)*dp(k,i,2) + g4(3)*dp(k,i,3) )
      enddo
   enddo
   call dgemm('N','N',ns,no,7*n,1.0d0,LL,ns,RR,7*n,0.0d0,f%OL(1,1,c),ns)
enddo
f%nq = merge(4, 2, mg)
allocate(f%XL(ns,n,f%nq), f%S(n,no,f%nq))
f%XL(:,:,1) = real(p1%X0,4)
if (mg) then
   f%XL(:,:,2:4) = real(p1%X1,4)
   do d = 1,3
      do i = 1,no
         do k = 1,n
            f%S(k,i,1+d) = real(p1%g(d,k,s)*psi(k,i) + 0.5d0*p1%ft(k,s)*dp(k,i,d),4)
         enddo
      enddo
   enddo
else
   do k = 1,n
      do m = 1,ns
         f%XL(m,k,2) = real(p1%g(1,k,s)*p1%X1(m,k,1) + p1%g(2,k,s)*p1%X1(m,k,2) + p1%g(3,k,s)*p1%X1(m,k,3),4)
      enddo
   enddo
   f%S(:,:,2) = real(psi,4)
endif
do i = 1,no
   do k = 1,n
      f%S(k,i,1) = real(p1%fr(k,s)*psi(k,i) + p1%g(1,k,s)*dp(k,i,1) + p1%g(2,k,s)*dp(k,i,2) &
                 + p1%g(3,k,s)*dp(k,i,3),4)
   enddo
enddo
do k = 1,n
   f%smax(k) = maxval(abs(f%S(k,:,1)))
   do d = 1,3
      f%smax(k) = max(f%smax(k), abs(p1%g(d,k,s))*maxval(abs(psi(k,:))) + 0.5d0*abs(p1%ft(k,s))*maxval(abs(dp(k,:,d))))
   enddo
enddo
deallocate(Cl, psi, dp, d2p, LL, RR)
end subroutine fock_prep

subroutine fock_add(nC, no, f, y, dw, V)
integer,intent(in) :: nC, no, y
type(fk_t),intent(in) :: f
real(8),intent(in) :: dw(3,natoms,*)
real(8),intent(inout) :: V(nC,no,3*natoms)
integer :: b, e, k, nk, i, j, q, kl(f%ng)
real(4),allocatable :: OL(:,:), L(:,:,:), R(:,:,:)
real(4) :: dk(f%ng)
b = (y-1)/3 + 1 ; e = y - 3*(b-1)
nk = 0
do k = 1,f%ng
   if (abs(dw(e,b,k))*f%smax(k) .lt. RTHR) cycle
   nk = nk + 1
   kl(nk) = k
   dk(nk) = real(dw(e,b,k),4)
enddo
if (nk .eq. 0 .and. b .ne. f%o) return
allocate(OL(f%ns,no))
if (nk .gt. 0) then
   allocate(R(nk,f%nq,no))
   do i = 1,no
      do q = 1,f%nq
         do j = 1,nk
            R(j,q,i) = dk(j)*f%S(kl(j),i,q)
         enddo
      enddo
   enddo
   if (nk .eq. f%ng) then
      call sgemm('N','N',f%ns,no,nk*f%nq,1.0,f%XL,f%ns,R,nk*f%nq,0.0,OL,f%ns)
   else
      allocate(L(f%ns,nk,f%nq))
      do q = 1,f%nq
         do j = 1,nk
            L(:,j,q) = f%XL(:,kl(j),q)
         enddo
      enddo
      call sgemm('N','N',f%ns,no,nk*f%nq,1.0,L,f%ns,R,nk*f%nq,0.0,OL,f%ns)
      deallocate(L)
   endif
   deallocate(R)
else
   OL = 0.0
endif
do i = 1,no
   V(f%gidx,i,y) = V(f%gidx,i,y) + dble(OL(:,i))
   if (b .eq. f%o) V(f%gidx,i,y) = V(f%gidx,i,y) + f%OL(:,i,e)
enddo
deallocate(OL)
end subroutine fock_add

subroutine energy_gradient_fock(nC, nsp, P, E, g, noa, Ca, Fa, nob, Cb, Fb)
integer,intent(in) :: nC, nsp, noa, nob
real(8),intent(in) :: P(nC,nC,nsp), Ca(nC,noa), Cb(nC,nob)
real(8),intent(out) :: E, g(3*natoms), Fa(nC,noa), Fb(nC,nob)
real(8),allocatable :: dw(:,:,:)
integer,allocatable :: latom(:), ar0(:), ar1(:)
type(pt_t) :: p1
integer :: ic, n, ns, nl, la, k, m, s, c, d, i0, o
real(8) :: fac, w, q0, v(3)
integer,parameter :: U2(3,3) = reshape((/1,2,3,2,4,5,3,5,6/),(/3,3/))
call points_setup()
allocate(latom(natoms+1), ar0(natoms+1), ar1(natoms+1))
E = 0.0d0 ; g = 0.0d0 ; Fa = 0.0d0 ; Fb = 0.0d0
fac = merge(2.0d0, 1.0d0, nsp .eq. 1)
do ic = 1,nch
   n = cn(ic) ; i0 = c0(ic) ; o = cown(ic)
   allocate(dw(3,natoms,n))
   call weights_slice(i0, n, dw)
   call chunk_eval(nC, nsp, P, ic, p1)
   ns = p1%ns
   do k = 1,n
      E = E + cw(i0+k)*p1%e(k)
      do la = 1,natoms
         g(3*la-2:3*la) = g(3*la-2:3*la) + p1%e(k)*dw(:,la,k)
      enddo
   enddo
   if (ns .gt. 0) then
      call chunk_rows(ns, p1%gidx, o, nl, latom, ar0, ar1)
      do la = 1,nl
         v = 0.0d0
         do k = 1,n
            w = cw(i0+k)
            do s = 1,nsp
               do m = ar0(la),ar1(la)
                  q0 = p1%fr(k,s)*p1%D0(m,k,s) + sum(p1%g(:,k,s)*p1%D1(m,k,:,s))
                  do c = 1,3
                     v(c) = v(c) - 2.0d0*fac*w*p1%X1(m,k,c)*q0
                     do d = 1,3
                        v(c) = v(c) - 2.0d0*fac*w*p1%X2(m,k,U2(c,d))*(p1%g(d,k,s)*p1%D0(m,k,s) + 0.5d0*p1%ft(k,s)*p1%D1(m,k,d,s))
                     enddo
                  enddo
               enddo
            enddo
         enddo
         g(3*latom(la)-2:3*latom(la)) = g(3*latom(la)-2:3*latom(la)) + v
         g(3*o-2:3*o) = g(3*o-2:3*o) - v
      enddo
      call fc1(1, noa, Ca, Fa)
      if (nsp .eq. 2) call fc1(2, nob, Cb, Fb)
   endif
   call chunk_free(p1)
   deallocate(dw)
enddo
deallocate(latom, ar0, ar1)

contains
subroutine fc1(s, no, Co, F)
integer,intent(in) :: s, no
real(8),intent(in) :: Co(nC,no)
real(8),intent(inout) :: F(nC,no)
real(8),allocatable :: V(:,:), Cl(:,:), M1(:,:), T(:,:)
integer :: kk, dd, i
allocate(V(ns,ns), Cl(ns,no), M1(ns,n), T(ns,n))
V = 0.0d0
do kk = 1,n
   M1(:,kk) = cw(i0+kk)*(0.5d0*p1%fr(kk,s)*p1%X0(:,kk) + p1%g(1,kk,s)*p1%X1(:,kk,1) + p1%g(2,kk,s)*p1%X1(:,kk,2) &
                         + p1%g(3,kk,s)*p1%X1(:,kk,3))
enddo
V = matmul(M1, transpose(p1%X0))
V = V + transpose(V)
do dd = 1,3
   do kk = 1,n
      T(:,kk) = 0.5d0*cw(i0+kk)*p1%ft(kk,s)*p1%X1(:,kk,dd)
   enddo
   V = V + matmul(T, transpose(p1%X1(:,:,dd)))
enddo
do i = 1,no
   Cl(:,i) = Co(p1%gidx,i)
enddo
Cl = matmul(V, Cl)
do i = 1,no
   F(p1%gidx,i) = F(p1%gidx,i) + Cl(:,i)
enddo
deallocate(V, Cl, M1, T)
end subroutine fc1
end subroutine energy_gradient_fock

subroutine xc_gresp_selftest(nC, nsp, P, noa, Ca, nob, Cb)
use mod_xc_hess, only: xc_hess_direct, xc_hess_direct_u, xc_vxc_deriv_occ, xc_vxc_deriv_occ_u
integer,intent(in) :: nC, nsp, noa, nob
real(8),intent(in) :: P(nC,nC,nsp), Ca(nC,noa), Cb(nC,nob)
real(8),parameter :: h = 2.0d-3
real(8) :: cf(4), sh(4), E, e0, cd0
real(8),allocatable :: g(:), g0(:), gn(:), d2(:,:,:,:), d2f(:,:,:,:), Hn(:,:), H2(:,:), VA(:,:,:,:), VB(:,:,:,:), Fa(:,:), Fb(:,:)
real(8),allocatable :: Fna(:,:), Fnb(:,:), VA0(:,:,:,:)
integer :: a, c, k, y, n3, info, ng0
real(8) :: er(4), mx(4), erf(2)
RTHR = 0.0d0 ; VTHR = 1.0d-13
n3 = 3*natoms
cf = (/ 1.0d0, -8.0d0, 8.0d0, -1.0d0 /)/12.0d0
sh = (/ -2.0d0, -1.0d0, 1.0d0, 2.0d0 /)
allocate(g(n3), g0(n3), gn(n3), d2(3,natoms,3,natoms), d2f(3,natoms,3,natoms), Hn(n3,n3), H2(n3,n3))
allocate(VA(nC,noa,3,natoms), VB(nC,max(1,nob),3,natoms), Fa(nC,noa), Fb(nC,nob), Fna(nC,noa), Fnb(nC,nob), VA0(nC,noa,3,natoms))
if (nsp .eq. 1) then
   call xc_hess_direct(nC, natoms, 2.0d0*P(:,:,1), d2f)
   call xc_vxc_deriv_occ(nC, natoms, noa, 2.0d0*P(:,:,1), Ca, VA)
   VA0 = VA
   call xc_gresp_fock(nC, 1, P, noa, Ca, VA)
else
   call xc_hess_direct_u(nC, natoms, P(:,:,1), P(:,:,2), d2f)
   call xc_vxc_deriv_occ_u(nC, natoms, noa, nob, P(:,:,1), P(:,:,2), Ca, Cb, VA, VB)
   VA0 = VA
   call xc_gresp_fock(nC, 2, P, noa, Ca, VA, nob, Cb, VB)
endif
d2 = d2f
call xc_gresp_hessian(nC, nsp, P, d2)
call energy_gradient_fock(nC, nsp, P, e0, g0, noa, Ca, Fa, nob, Cb, Fb)
ng0 = ngrids
print '(A,I0,A,F18.10)', ' XC grid response self-test: points ', ng0, '  E ', e0
er = 0.0d0 ; mx = 0.0d0 ; erf = 0.0d0
do a = 1,natoms
   do c = 1,3
      y = 3*(a-1) + c
      cd0 = atoms(a)%coor(c)
      gn(y) = 0.0d0 ; Hn(:,y) = 0.0d0 ; Fna = 0.0d0 ; Fnb = 0.0d0
      do k = 1,4
         atoms(a)%coor(c) = cd0 + sh(k)*h/ans2bohr
         call gridgen(info)
         if (ngrids .ne. ng0) print *, 'XC grid response self-test: point count changed', ngrids, ng0
         call energy_gradient_fock(nC, nsp, P, E, g, noa, Ca, Fa, nob, Cb, Fb)
         gn(y) = gn(y) + cf(k)*E/h
         Hn(:,y) = Hn(:,y) + cf(k)*g/h
         Fna = Fna + cf(k)*Fa/h ; Fnb = Fnb + cf(k)*Fb/h
      enddo
      atoms(a)%coor(c) = cd0
      er(3) = max(er(3), maxval(abs(Fna - VA(:,:,c,a)))) ; mx(3) = max(mx(3), maxval(abs(Fna)))
      erf(2) = max(erf(2), maxval(abs(Fna - VA0(:,:,c,a))))
      if (nsp .eq. 2 .and. nob .gt. 0) er(3) = max(er(3), maxval(abs(Fnb - VB(:,:,c,a))))
   enddo
enddo
call gridgen(info)
er(1) = maxval(abs(gn-g0)) ; mx(1) = maxval(abs(gn))
H2 = reshape(d2, (/n3,n3/))
er(2) = maxval(abs(Hn-H2)) ; mx(2) = maxval(abs(Hn))
H2 = reshape(d2f, (/n3,n3/))
erf(1) = maxval(abs(Hn-H2))
print '(A,4(A,ES9.2,A,ES9.2))', ' XC grid response self-test: max error / max value', '  gradient', er(1), ' /', mx(1), &
   '  Hessian', er(2), ' /', mx(2), '  dV/dR C', er(3), ' /', mx(3), '  fixed grid: Hessian', erf(1), '  dV/dR C', erf(2)
end subroutine xc_gresp_selftest

end module mod_xc_hess_gresp
