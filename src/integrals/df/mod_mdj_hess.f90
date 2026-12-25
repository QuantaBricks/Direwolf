! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! RI-J Hermite kernel, Hessian passes (see mod_mdj_data, mod_mdj_deriv): b and its first

module mod_mdj_hess
use mod_mdj_data
use mod_mdj_kernels
use mod_mdj_deriv
implicit none
private
public :: mdj_b1_pair, mdj_hess_pair

contains

subroutine mdj_b1_pair(ish, jsh, Dm, schw, auxb, cut, ldG, G0, GI, GJ, GK)
   integer(c_int), intent(in) :: ish, jsh
   integer(c_long), intent(in) :: ldG
   real(8), intent(in) :: Dm(0:*), schw, auxb(0:*), cut
   real(8), intent(inout) :: G0(0:*), GI(0:*), GJ(0:*), GK(0:*)
   type(pair_t) :: Pr
   type(term_t) :: T4(0:15)
   integer :: li, lj, L, nci, ncj, nh1, pa, pb, aa, bb, c, nt, lk, n, nhk, q0, h2, h, v, ix, k
   integer :: ic(0:2, 0:NCO-1), jc(0:2, 0:NCO-1)
   integer(8) :: slot
   real(8) :: Dc(0:NCO*NCO-1), Dh(0:NHP1-1, 0:6), dmax, AB2, p, Kab, Pc(3), a, b, w, d, l_, vA, vB
   real(8) :: Ex(0:EI_T,0:EI_IJ,0:EI_IJ), Ey(0:EI_T,0:EI_IJ,0:EI_IJ), Ez(0:EI_T,0:EI_IJ,0:EI_IJ)
   real(8) :: B0(0:NB-1,0:NHMAX-1), B1(0:NB-1,0:NHMAX-1), F(0:NB-1,0:NMAX), acc(0:NB-1, 0:6)
   real(8) :: al(0:NB-1), X(0:NB-1), Y(0:NB-1), Z(0:NB-1), T_(0:NB-1), lam(0:NB-1)
   call pair_setup(ish, jsh, Pr)
   li = Pr%li; lj = Pr%lj; L = li + lj; nci = ncart(li); ncj = ncart(lj)
   nh1 = nherm(L + 1)
   call to_cart(li, lj, Dm, nfun(li), Dc)
   dmax = 0.0d0
   do k = 0, nci*ncj - 1
      dmax = max(dmax, abs(Dc(k)))
   end do
   if (dmax .eq. 0.0d0) return
   AB2 = pair_ab2(Pr)
   do aa = 0, nci - 1
      call cart_xyz(li, aa, ic(0,aa), ic(1,aa), ic(2,aa))
   end do
   do bb = 0, ncj - 1
      call cart_xyz(lj, bb, jc(0,bb), jc(1,bb), jc(2,bb))
   end do
   do pa = 0, Pr%ni - 1
      do pb = 0, Pr%nj - 1
         call pair_hermite_setup(Pr, pa, pb, AB2, p, Kab, Pc)
         if (abs(Kab)*dmax*(PI/p)**1.5d0 .lt. SCREEN_PRIM) cycle
         a = m_env(Pr%pe_i + pa); b = m_env(Pr%pe_j + pb)
         call herm1d(li + 1, lj + 1, p, Pc(1)-Pr%A(1), Pc(1)-Pr%B(1), Ex)
         call herm1d(li + 1, lj + 1, p, Pc(2)-Pr%A(2), Pc(2)-Pr%B(2), Ey)
         call herm1d(li + 1, lj + 1, p, Pc(3)-Pr%A(3), Pc(3)-Pr%B(3), Ez)
         Dh = 0.0d0
         do bb = 0, ncj - 1
            do aa = 0, nci - 1
               w = Dc(bb*nci + aa)*Kab
               if (w .eq. 0.0d0) cycle
               do c = 0, 6
                  nt = op_terms(T4, ops_b1(c), ic(:,aa), jc(:,bb), a, b)
                  call add_terms(Dh(:,c), nh1, T4, nt, ic(:,aa), jc(:,bb), w, Ex, Ey, Ez)
               end do
            end do
         end do
         do lk = 0, lmaxa_used
            if (nq(lk) .eq. 0) cycle
            n = L + 1 + lk; nhk = nherm(lk)
            do q0 = 0, nqp(lk) - 1, NB
               call lanes_setup(lk, q0, p, Pc, schw, auxb, cut, .false., auxb, 0.0d0, al, X, Y, Z, T_, lam)
               if (.not. any_lane(lam)) cycle
               call boys_lanes(n, T_, F)
               call rtab_lanes(n, al, X, Y, Z, F, B0, B1)
               do h2 = 0, nhk - 1
                  acc = 0.0d0
                  do h = 0, nh1 - 1
                     do c = 0, 6
                        d = Dh(h,c)
                        if (d .eq. 0.0d0) cycle
                        acc(:,c) = acc(:,c) + d*B0(:, sumtab(L+1,lk)%s(h*nhk + h2))
                     end do
                  end do
                  slot = gbase(lk) + int(h2,8)*nqp(lk) + q0
                  do v = 0, NB - 1
                     l_ = lam(v)
                     G0(slot + v) = G0(slot + v) + l_*acc(v,0)
                     do ix = 0, 2
                        vA = l_*acc(v,1+ix); vB = l_*acc(v,4+ix)
                        GI(ix*ldG + slot + v) = GI(ix*ldG + slot + v) - vA
                        GJ(ix*ldG + slot + v) = GJ(ix*ldG + slot + v) - vB
                        GK(ix*ldG + slot + v) = GK(ix*ldG + slot + v) + (vA + vB)
                     end do
                  end do
               end do
            end do
         end do
      end do
   end do
end subroutine

subroutine mdj_hess_pair(ish, jsh, Dm, Hc, schw, auxb, cut, nat, atomI, atomJ, d2)
   integer(c_int), intent(in) :: ish, jsh, nat, atomI, atomJ
   real(8), intent(in) :: Dm(0:*), Hc(0:*), schw, auxb(0:*), cut
   real(8), intent(inout) :: d2(0:2, 0:nat-1, 0:2, 0:nat-1)
   type(pair_t) :: Pr
   type(term_t) :: T4(0:15)
   integer :: li, lj, L, nci, ncj, nh2, pa, pb, aa, bb, c, nt, k, KK, h, x, y, aI, aJ, kk_
   integer :: ic(0:2, 0:NCO-1), jc(0:2, 0:NCO-1)
   real(8) :: Dc(0:NCO*NCO-1), Wm(0:NHP2-1, 0:20), dmax, AB2, p, Kab, Pc(3), a, b, w, s, val(0:20)
   real(8) :: AA_(0:2,0:2), AB_(0:2,0:2), BB_(0:2,0:2), ik, jk
   real(8) :: Ex(0:EI_T,0:EI_IJ,0:EI_IJ), Ey(0:EI_T,0:EI_IJ,0:EI_IJ), Ez(0:EI_T,0:EI_IJ,0:EI_IJ)
   call pair_setup(ish, jsh, Pr)
   aI = atomI; aJ = atomJ
   li = Pr%li; lj = Pr%lj; L = li + lj; nci = ncart(li); ncj = ncart(lj)
   nh2 = nherm(L + 2)
   call to_cart(li, lj, Dm, nfun(li), Dc)
   dmax = 0.0d0
   do k = 0, nci*ncj - 1
      dmax = max(dmax, abs(Dc(k)))
   end do
   if (dmax .eq. 0.0d0) return
   AB2 = pair_ab2(Pr)
   do aa = 0, nci - 1
      call cart_xyz(li, aa, ic(0,aa), ic(1,aa), ic(2,aa))
   end do
   do bb = 0, ncj - 1
      call cart_xyz(lj, bb, jc(0,bb), jc(1,bb), jc(2,bb))
   end do
   call vat_prepare(nat, nh2)
   do pa = 0, Pr%ni - 1
      do pb = 0, Pr%nj - 1
         call pair_hermite_setup(Pr, pa, pb, AB2, p, Kab, Pc)
         if (abs(Kab)*dmax*(PI/p)**1.5d0 .lt. SCREEN_PRIM) cycle
         a = m_env(Pr%pe_i + pa); b = m_env(Pr%pe_j + pb)
         call herm1d(li + 2, lj + 2, p, Pc(1)-Pr%A(1), Pc(1)-Pr%B(1), Ex)
         call herm1d(li + 2, lj + 2, p, Pc(2)-Pr%A(2), Pc(2)-Pr%B(2), Ey)
         call herm1d(li + 2, lj + 2, p, Pc(3)-Pr%A(3), Pc(3)-Pr%B(3), Ez)
         Wm = 0.0d0
         do bb = 0, ncj - 1
            do aa = 0, nci - 1
               w = Dc(bb*nci + aa)*Kab
               if (w .eq. 0.0d0) cycle
               do c = 0, 20
                  nt = op_terms(T4, ops_h(c), ic(:,aa), jc(:,bb), a, b)
                  call add_terms(Wm(:,c), nh2, T4, nt, ic(:,aa), jc(:,bb), w, Ex, Ey, Ez)
               end do
            end do
         end do
         call vat_accumulate(L + 2, Hc, p, Pc, schw, auxb, cut)
         do k = 0, vt_nlist - 1
            KK = vt_list(k)
            do c = 0, 20
               s = 0.0d0
               do h = 0, nh2 - 1
                  s = s + Wm(h,c)*vt_V(int(KK,8)*nh2 + h)
               end do
               val(c) = s
            end do
            c = 0
            do x = 0, 2
               do y = x, 2
                  AA_(x,y) = val(c); AA_(y,x) = val(c); c = c + 1
               end do
            end do
            do x = 0, 2
               do y = 0, 2
                  AB_(x,y) = val(c); c = c + 1
               end do
            end do
            do x = 0, 2
               do y = x, 2
                  BB_(x,y) = val(c); BB_(y,x) = val(c); c = c + 1
               end do
            end do
            kk_ = KK
            do x = 0, 2
               do y = 0, 2
                  d2(x,aI,y,aI) = d2(x,aI,y,aI) + AA_(x,y)
                  d2(x,aJ,y,aJ) = d2(x,aJ,y,aJ) + BB_(x,y)
                  d2(x,aI,y,aJ) = d2(x,aI,y,aJ) + AB_(x,y)
                  d2(x,aJ,y,aI) = d2(x,aJ,y,aI) + AB_(y,x)
                  ik = -(AA_(x,y) + AB_(x,y))
                  d2(x,aI,y,kk_) = d2(x,aI,y,kk_) + ik;  d2(y,kk_,x,aI) = d2(y,kk_,x,aI) + ik
                  jk = -(AB_(y,x) + BB_(x,y))
                  d2(x,aJ,y,kk_) = d2(x,aJ,y,kk_) + jk;  d2(y,kk_,x,aJ) = d2(y,kk_,x,aJ) + jk
                  d2(x,kk_,y,kk_) = d2(x,kk_,y,kk_) + (AA_(x,y) + AB_(x,y) + AB_(y,x) + BB_(x,y))
               end do
            end do
         end do
         call vat_clear()
      end do
   end do
end subroutine

end module mod_mdj_hess
