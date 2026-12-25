! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! RI-J Hermite kernel, derivative machinery shared by the gradient and Hessian passes

module mod_mdj_deriv
use mod_mdj_data
use mod_mdj_kernels
implicit none
public

type term_t
   real(8) :: c
   integer :: di(0:2), dj(0:2)
end type

real(8), allocatable, save :: vt_V(:)
logical, allocatable, save :: vt_touched(:)
integer, allocatable, save :: vt_list(:)
integer, save :: vt_nh = 0, vt_nlist = 0, vt_nat = 0
!$omp threadprivate(vt_V, vt_touched, vt_list, vt_nh, vt_nlist, vt_nat)

contains

integer function apply_D(TT, n, cen, d, i3, j3, a, b)
   type(term_t), intent(inout) :: TT(0:15)
   integer, intent(in) :: n, cen, d, i3(0:2), j3(0:2)
   real(8), intent(in) :: a, b
   type(term_t) :: out(0:15), pp, qq
   integer :: k, m, cur
   real(8) :: ex
   m = 0
   ex = merge(a, b, cen .eq. 0)
   do k = 0, n - 1
      pp = TT(k)
      pp%c = TT(k)%c*2.0d0*ex
      if (cen .eq. 0) then
         pp%di(d) = pp%di(d) + 1
      else
         pp%dj(d) = pp%dj(d) + 1
      end if
      out(m) = pp; m = m + 1
      if (cen .eq. 0) then
         cur = i3(d) + TT(k)%di(d)
      else
         cur = j3(d) + TT(k)%dj(d)
      end if
      if (cur .gt. 0) then
         qq = TT(k)
         qq%c = -TT(k)%c*cur
         if (cen .eq. 0) then
            qq%di(d) = qq%di(d) - 1
         else
            qq%dj(d) = qq%dj(d) - 1
         end if
         out(m) = qq; m = m + 1
      end if
   end do
   TT(0:m-1) = out(0:m-1)
   apply_D = m
end function

integer function op_terms(TT, op, i3, j3, a, b)
   type(term_t), intent(out) :: TT(0:15)
   type(op_t), intent(in) :: op
   integer, intent(in) :: i3(0:2), j3(0:2)
   real(8), intent(in) :: a, b
   integer :: n, s
   TT(0) = term_t(1.0d0, [0,0,0], [0,0,0])
   n = 1
   do s = 1, op%n
      n = apply_D(TT, n, op%cen(s), op%dir(s), i3, j3, a, b)
   end do
   op_terms = n
end function

subroutine add_terms(row, nh, TT, n, i3, j3, w, Ex, Ey, Ez)
   real(8), intent(inout) :: row(0:*)
   integer, intent(in) :: nh, n, i3(0:2), j3(0:2)
   type(term_t), intent(in) :: TT(0:15)
   real(8), intent(in) :: w
   real(8), intent(in) :: Ex(0:EI_T,0:EI_IJ,0:EI_IJ), Ey(0:EI_T,0:EI_IJ,0:EI_IJ), Ez(0:EI_T,0:EI_IJ,0:EI_IJ)
   integer :: k, ix, iy, iz, jx, jy, jz, sx, sy, sz, h, t, u, v
   real(8) :: wc
   do k = 0, n - 1
      ix = i3(0) + TT(k)%di(0); iy = i3(1) + TT(k)%di(1); iz = i3(2) + TT(k)%di(2)
      jx = j3(0) + TT(k)%dj(0); jy = j3(1) + TT(k)%dj(1); jz = j3(2) + TT(k)%dj(2)
      if (ix .lt. 0 .or. iy .lt. 0 .or. iz .lt. 0 .or. jx .lt. 0 .or. jy .lt. 0 .or. jz .lt. 0) cycle
      wc = w*TT(k)%c
      sx = ix + jx; sy = iy + jy; sz = iz + jz
      do h = 0, nh - 1
         t = htu(0,h); u = htu(1,h); v = htu(2,h)
         if (t .gt. sx .or. u .gt. sy .or. v .gt. sz) cycle
         row(h) = row(h) + wc*Ex(t,jx,ix)*Ey(u,jy,iy)*Ez(v,jz,iz)
      end do
   end do
end subroutine

pure real(8) function ev3(i3, j3, Ex, Ey, Ez, V)
   integer, intent(in) :: i3(0:2), j3(0:2)
   real(8), intent(in) :: Ex(0:EI_T,0:EI_IJ,0:EI_IJ), Ey(0:EI_T,0:EI_IJ,0:EI_IJ), Ez(0:EI_T,0:EI_IJ,0:EI_IJ), V(0:*)
   integer :: tx, ty, tz
   real(8) :: s, e1, e2
   s = 0.0d0
   do tx = 0, i3(0) + j3(0)
      e1 = Ex(tx, j3(0), i3(0))
      if (e1 .eq. 0.0d0) cycle
      do ty = 0, i3(1) + j3(1)
         e2 = e1*Ey(ty, j3(1), i3(1))
         if (e2 .eq. 0.0d0) cycle
         do tz = 0, i3(2) + j3(2)
            s = s + e2*Ez(tz, j3(2), i3(2))*V(cid(tx,ty,tz))
         end do
      end do
   end do
   ev3 = s
end function

subroutine vat_prepare(nat, nh)
   integer, intent(in) :: nat, nh
   integer(8) :: need
   need = int(nat,8)*nh
   if (.not. allocated(vt_V)) then
      allocate(vt_V(0:need-1)); vt_V = 0.0d0
      if (allocated(vt_touched)) vt_touched = .false.
   else if (need .gt. size(vt_V, kind=8)) then
      deallocate(vt_V); allocate(vt_V(0:need-1)); vt_V = 0.0d0
      if (allocated(vt_touched)) vt_touched = .false.
   end if
   if (nat .gt. vt_nat) then
      if (allocated(vt_touched)) deallocate(vt_touched, vt_list)
      allocate(vt_touched(0:nat-1), vt_list(0:nat-1))
      vt_touched = .false.
      vt_nat = nat
   end if
   vt_nh = nh; vt_nlist = 0
end subroutine

subroutine vat_clear()
   integer :: k, a
   do k = 0, vt_nlist - 1
      a = vt_list(k)
      vt_V(int(a,8)*vt_nh : int(a,8)*vt_nh + vt_nh - 1) = 0.0d0
      vt_touched(a) = .false.
   end do
   vt_nlist = 0
end subroutine

subroutine vat_accumulate(Lt, Hc, p, Pc, schw, auxb, cut0)
   integer, intent(in) :: Lt
   real(8), intent(in) :: Hc(0:*), p, Pc(3), schw, auxb(0:*), cut0
   real(8) :: B0(0:NB-1,0:NHMAX-1), B1(0:NB-1,0:NHMAX-1), F(0:NB-1,0:NMAX), W(0:NB-1,0:NHA-1)
   real(8) :: al(0:NB-1), X(0:NB-1), Y(0:NB-1), Z(0:NB-1), T_(0:NB-1), lam(0:NB-1), acc(0:NB-1)
   real(8) :: Vl(0:NB-1, 0:NHP2-1)
   integer :: nh, lk, n, nhk, q0, h2, h, v, at
   integer(8) :: hp, va
   nh = nherm(Lt)
   do lk = 0, lmaxa_used
      if (nq(lk) .eq. 0) cycle
      n = Lt + lk; nhk = nherm(lk)
      do q0 = 0, nqp(lk) - 1, NB
         call lanes_setup(lk, q0, p, Pc, schw, auxb, cut0, .false., auxb, 0.0d0, al, X, Y, Z, T_, lam)
         if (.not. any_lane(lam)) cycle
         call boys_lanes(n, T_, F)
         call rtab_lanes(n, al, X, Y, Z, F, B0, B1)
         do h2 = 0, nhk - 1
            hp = gbase(lk) + int(h2,8)*nqp(lk) + q0
            W(:,h2) = lam*Hc(hp:hp+NB-1)
         end do
         do h = 0, nh - 1
            acc = 0.0d0
            do h2 = 0, nhk - 1
               acc = acc + W(:,h2)*B0(:, sumtab(Lt,lk)%s(h*nhk + h2))
            end do
            Vl(:,h) = acc
         end do
         do v = 0, NB - 1
            if (lam(v) .eq. 0.0d0) cycle
            at = qt(lk)%atom(q0 + v)
            if (at .lt. 0) cycle
            if (.not. vt_touched(at)) then
               vt_touched(at) = .true.; vt_list(vt_nlist) = at; vt_nlist = vt_nlist + 1
            end if
            va = int(at,8)*nh
            do h = 0, nh - 1
               vt_V(va + h) = vt_V(va + h) + Vl(v,h)
            end do
         end do
      end do
   end do
end subroutine

end module mod_mdj_deriv
