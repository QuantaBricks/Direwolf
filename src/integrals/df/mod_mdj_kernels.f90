! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! RI-J Hermite kernel, shared pieces (see mod_mdj_data for the method): 1D Hermite

module mod_mdj_kernels
use mod_mdj_data
implicit none
public

integer, parameter :: EI_T = LMAXP + 4, EI_IJ = LMAXO + 2

type pair_t
   integer :: li, lj, ni, nj, ati, atj
   real(8) :: A(3), B(3)
   integer :: pe_i, pe_j, pc_i, pc_j
end type

contains

pure subroutine herm1d(li, lj, p, PA, PB, E)
   integer, intent(in) :: li, lj
   real(8), intent(in) :: p, PA, PB
   real(8), intent(inout) :: E(0:EI_T, 0:EI_IJ, 0:EI_IJ)
   real(8) :: h, X, v
   integer :: i, j, pi, pj, tm, t
   h = 0.5d0/p
   E(0,0,0) = 1.0d0
   do i = 0, li
      do j = 0, lj
         if (i .eq. 0 .and. j .eq. 0) cycle
         if (j .eq. 0) then
            pi = i - 1; pj = 0; X = PA
         else
            pi = i; pj = j - 1; X = PB
         end if
         tm = pi + pj
         do t = 0, i + j
            v = 0.0d0
            if (t .gt. 0 .and. t-1 .le. tm) v = v + h*E(t-1,pj,pi)
            if (t .le. tm) v = v + X*E(t,pj,pi)
            if (t+1 .le. tm) v = v + (t+1)*E(t+1,pj,pi)
            E(t,j,i) = v
         end do
      end do
   end do
end subroutine

subroutine pair_setup(ish, jsh, Pr)
   integer, intent(in) :: ish, jsh
   type(pair_t), intent(out) :: Pr
   Pr%li = m_bas(2,ish+1); Pr%lj = m_bas(2,jsh+1)
   Pr%ati = m_bas(1,ish+1); Pr%atj = m_bas(1,jsh+1)
   Pr%A = m_env(m_atm(2,Pr%ati+1)+1 : m_atm(2,Pr%ati+1)+3)
   Pr%B = m_env(m_atm(2,Pr%atj+1)+1 : m_atm(2,Pr%atj+1)+3)
   Pr%ni = m_bas(3,ish+1); Pr%nj = m_bas(3,jsh+1)
   Pr%pe_i = m_bas(6,ish+1) + 1; Pr%pe_j = m_bas(6,jsh+1) + 1
   Pr%pc_i = m_bas(7,ish+1) + 1; Pr%pc_j = m_bas(7,jsh+1) + 1
end subroutine

pure real(8) function pair_ab2(Pr)
   type(pair_t), intent(in) :: Pr
   pair_ab2 = (Pr%A(1)-Pr%B(1))*(Pr%A(1)-Pr%B(1)) + (Pr%A(2)-Pr%B(2))*(Pr%A(2)-Pr%B(2)) + (Pr%A(3)-Pr%B(3))*(Pr%A(3)-Pr%B(3))
end function

subroutine pair_hermite_setup(Pr, pa, pb, AB2, p, Kab, Pc)
   type(pair_t), intent(in) :: Pr
   integer, intent(in) :: pa, pb
   real(8), intent(in) :: AB2
   real(8), intent(out) :: p, Kab, Pc(3)
   real(8) :: a, b
   integer :: d
   a = m_env(Pr%pe_i + pa); b = m_env(Pr%pe_j + pb); p = a + b
   Kab = exp(-a*b/p*AB2)*m_env(Pr%pc_i + pa)*m_env(Pr%pc_j + pb)
   do d = 1, 3
      Pc(d) = (a*Pr%A(d) + b*Pr%B(d))/p
   end do
end subroutine

subroutine to_cart(li, lj, X, ldx, Xc)
   integer, intent(in) :: li, lj, ldx
   real(8), intent(in) :: X(0:*)
   real(8), intent(out) :: Xc(0:*)
   real(8) :: tmp(0:NCO*NCO-1), s
   integer :: nci, ncj, di, dj, a, b, m, bb
   nci = ncart(li); ncj = ncart(lj); di = nfun(li); dj = nfun(lj)
   do b = 0, dj - 1
      do a = 0, nci - 1
         s = 0.0d0
         do m = 0, di - 1
            s = s + c2s(li)%r(m,a)*X(b*ldx + m)
         end do
         tmp(b*nci + a) = s
      end do
   end do
   do bb = 0, ncj - 1
      do a = 0, nci - 1
         s = 0.0d0
         do b = 0, dj - 1
            s = s + tmp(b*nci + a)*c2s(lj)%r(b,bb)
         end do
         Xc(bb*nci + a) = s
      end do
   end do
end subroutine

subroutine cart2sph_blk(li, lj, Jc, Js)
   integer, intent(in) :: li, lj
   real(8), intent(in) :: Jc(0:*)
   real(8), intent(out) :: Js(0:*)
   real(8) :: tmp(0:NCO*NCO-1), s
   integer :: nci, ncj, di, dj, bb, m, aa, n2
   nci = ncart(li); ncj = ncart(lj); di = nfun(li); dj = nfun(lj)
   do bb = 0, ncj - 1
      do m = 0, di - 1
         s = 0.0d0
         do aa = 0, nci - 1
            s = s + c2s(li)%r(m,aa)*Jc(bb*nci + aa)
         end do
         tmp(bb*di + m) = s
      end do
   end do
   do n2 = 0, dj - 1
      do m = 0, di - 1
         s = 0.0d0
         do bb = 0, ncj - 1
            s = s + tmp(bb*di + m)*c2s(lj)%r(n2,bb)
         end do
         Js(n2*di + m) = s
      end do
   end do
end subroutine

subroutine boys_lanes(n, T, F)
   integer, intent(in) :: n
   real(8), intent(in) :: T(0:NB-1)
   real(8), intent(out) :: F(0:NB-1, 0:NMAX)
   real(8) :: tt, b, d, fn, e
   integer :: v, i, k
   do v = 0, NB - 1
      tt = T(v)
      if (tt .ge. BTMAX) then
         b = 0.5d0/tt
         F(v,0) = 0.886226925452758013649d0/sqrt(tt)
         do i = 1, n
            F(v,i) = b*(2*i-1)*F(v,i-1)
         end do
      else
         k = int(tt/BH + 0.5d0)
         d = k*BH - tt
         fn = btab(n,k) + d*(btab(n+1,k) + d*(btab(n+2,k)/2 + d*(btab(n+3,k)/6 + d*(btab(n+4,k)/24 &
            + d*(btab(n+5,k)/120 + d*btab(n+6,k)/720)))))
         F(v,n) = fn
         if (n .gt. 0) then
            e = exp(-tt)
            do i = n, 1, -1
               F(v,i-1) = (2*tt*F(v,i) + e)/(2*i-1)
            end do
         end if
      end if
   end do
end subroutine

subroutine rtab_lanes(n, al, X, Y, Z, F, B0, B1)
   integer, intent(in) :: n
   real(8), intent(in) :: al(0:NB-1), X(0:NB-1), Y(0:NB-1), Z(0:NB-1), F(0:NB-1, 0:NMAX)
   real(8), intent(inout) :: B0(0:NB-1, 0:NHMAX-1), B1(0:NB-1, 0:NHMAX-1)
   real(8) :: m2a(0:NB-1), pwl(0:NB-1, 0:NMAX)
   integer :: v, i, j
   logical :: in0
   if (n .eq. 0) then
      B0(:,0) = F(:,0)
      return
   end if
   do v = 0, NB - 1
      m2a(v) = -2.0d0*al(v); pwl(v,0) = 1.0d0
   end do
   do i = 1, n
      do v = 0, NB - 1
         pwl(v,i) = pwl(v,i-1)*m2a(v)
      end do
   end do
   in0 = (iand(n, 1) .eq. 0)
   if (in0) then
      B0(:,0) = F(:,n)*pwl(:,n)
   else
      B1(:,0) = F(:,n)*pwl(:,n)
   end if
   do j = 1, n
      if (in0) then
         call level(B0, B1, j, n - j)
      else
         call level(B1, B0, j, n - j)
      end if
      in0 = .not. in0
   end do
contains
   subroutine level(pv, nx, j, lev)
      real(8), intent(in) :: pv(0:NB-1, 0:NHMAX-1)
      real(8), intent(inout) :: nx(0:NB-1, 0:NHMAX-1)
      integer, intent(in) :: j, lev
      integer :: k, w
      real(8) :: m
      do w = 0, NB - 1
         nx(w,0) = F(w,lev)*pwl(w,lev)
      end do
      do k = 1, nherm(j) - 1
         if (cmul(k) .ne. 0) then
            m = cmul(k)
            select case (cdir(k))
            case (0)
               nx(:,k) = X*pv(:,cp1(k)) + m*pv(:,cp2(k))
            case (1)
               nx(:,k) = Y*pv(:,cp1(k)) + m*pv(:,cp2(k))
            case default
               nx(:,k) = Z*pv(:,cp1(k)) + m*pv(:,cp2(k))
            end select
         else
            select case (cdir(k))
            case (0)
               nx(:,k) = X*pv(:,cp1(k))
            case (1)
               nx(:,k) = Y*pv(:,cp1(k))
            case default
               nx(:,k) = Z*pv(:,cp1(k))
            end select
         end if
      end do
   end subroutine
end subroutine

subroutine lanes_setup(lk, q0, p, Pc, schw, bnd1, cut1, use2, bnd2, cut2, al, X, Y, Z, T, lam)
   integer, intent(in) :: lk, q0
   real(8), intent(in) :: p, Pc(3), schw, bnd1(0:*), cut1, bnd2(0:*), cut2
   logical, intent(in) :: use2
   real(8), intent(out) :: al(0:NB-1), X(0:NB-1), Y(0:NB-1), Z(0:NB-1), T(0:NB-1), lam(0:NB-1)
   integer :: v, q, k
   real(8) :: g, pg
   logical :: keep
   do v = 0, NB - 1
      q = q0 + v; k = qt(lk)%shell(q)
      g = qt(lk)%ex(q); pg = p + g
      al(v) = p*g/pg
      X(v) = Pc(1) - qt(lk)%cx(q); Y(v) = Pc(2) - qt(lk)%cy(q); Z(v) = Pc(3) - qt(lk)%cz(q)
      T(v) = al(v)*(X(v)*X(v) + Y(v)*Y(v) + Z(v)*Z(v))
      keep = (k .ge. 0)
      if (keep) keep = (schw*bnd1(k) .ge. cut1)
      if (keep .and. use2) keep = (schw*bnd2(k) .ge. cut2)
      if (keep) then
         lam(v) = LAMC/(p*g*sqrt(pg))
      else
         lam(v) = 0.0d0
      end if
   end do
end subroutine

pure logical function any_lane(lam)
   real(8), intent(in) :: lam(0:NB-1)
   integer :: v
   any_lane = .false.
   do v = 0, NB - 1
      if (lam(v) .ne. 0.0d0) any_lane = .true.
   end do
end function

end module mod_mdj_kernels
