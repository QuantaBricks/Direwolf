! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! RI-J Hermite kernel, energy side (see mod_mdj_data): the b-pass (G += Hermite

module mod_mdj_coulomb
use mod_mdj_data
use mod_mdj_kernels
implicit none
private
public :: mdj_bpass_pair, mdj_bfinal, mdj_jprep, mdj_jpass_pair, mdj_bpass_multi, mdj_jpass_multi, mdj_b3c_pair

contains

pure subroutine cart_lists(li, lj, ix, iy, iz, jx, jy, jz)
   integer, intent(in) :: li, lj
   integer, intent(out) :: ix(0:NCO-1), iy(0:NCO-1), iz(0:NCO-1), jx(0:NCO-1), jy(0:NCO-1), jz(0:NCO-1)
   integer :: a
   do a = 0, ncart(li) - 1
      call cart_xyz(li, a, ix(a), iy(a), iz(a))
   end do
   do a = 0, ncart(lj) - 1
      call cart_xyz(lj, a, jx(a), jy(a), jz(a))
   end do
end subroutine

subroutine mdj_bpass_pair(ish, jsh, Dm, schw, auxb, cut, G)
   integer(c_int), intent(in) :: ish, jsh
   real(8), intent(in) :: Dm(0:*), schw, auxb(0:*), cut
   real(8), intent(inout) :: G(0:*)
   type(pair_t) :: Pr
   integer :: li, lj, L, nci, ncj, nhL, pa, pb, h, o, t, u, v, bb, aa, lk, n, nhk, q0, h2, w
   integer :: ix(0:NCO-1), iy(0:NCO-1), iz(0:NCO-1), jx(0:NCO-1), jy(0:NCO-1), jz(0:NCO-1)
   real(8) :: Dc(0:NCO*NCO-1), Dh(0:NHP-1), dmax, AB2, p, Kab, Pc(3), s, d
   real(8) :: Ex(0:EI_T,0:EI_IJ,0:EI_IJ), Ey(0:EI_T,0:EI_IJ,0:EI_IJ), Ez(0:EI_T,0:EI_IJ,0:EI_IJ)
   real(8) :: B0(0:NB-1,0:NHMAX-1), B1(0:NB-1,0:NHMAX-1), F(0:NB-1,0:NMAX)
   real(8) :: al(0:NB-1), X(0:NB-1), Y(0:NB-1), Z(0:NB-1), T_(0:NB-1), lam(0:NB-1), acc(0:NB-1)
   integer(8) :: gp
   call pair_setup(ish, jsh, Pr)
   li = Pr%li; lj = Pr%lj; L = li + lj; nci = ncart(li); ncj = ncart(lj); nhL = nherm(L)
   call to_cart(li, lj, Dm, nfun(li), Dc)
   dmax = 0.0d0
   do w = 0, nci*ncj - 1
      dmax = max(dmax, abs(Dc(w)))
   end do
   if (dmax .eq. 0.0d0) return
   AB2 = pair_ab2(Pr)
   call cart_lists(li, lj, ix, iy, iz, jx, jy, jz)
   do pa = 0, Pr%ni - 1
      do pb = 0, Pr%nj - 1
         call pair_hermite_setup(Pr, pa, pb, AB2, p, Kab, Pc)
         if (abs(Kab)*dmax*(PI/p)**1.5d0 .lt. SCREEN_PRIM) cycle
         call herm1d(li, lj, p, Pc(1)-Pr%A(1), Pc(1)-Pr%B(1), Ex)
         call herm1d(li, lj, p, Pc(2)-Pr%A(2), Pc(2)-Pr%B(2), Ey)
         call herm1d(li, lj, p, Pc(3)-Pr%A(3), Pc(3)-Pr%B(3), Ez)
         do h = 0, nhL - 1
            o = hoff(h,L); t = o/(DD*DD); u = mod(o/DD, DD); v = mod(o, DD)
            s = 0.0d0
            do bb = 0, ncj - 1
               do aa = 0, nci - 1
                  if (t .gt. ix(aa)+jx(bb) .or. u .gt. iy(aa)+jy(bb) .or. v .gt. iz(aa)+jz(bb)) cycle
                  s = s + Dc(bb*nci + aa)*Ex(t,jx(bb),ix(aa))*Ey(u,jy(bb),iy(aa))*Ez(v,jz(bb),iz(aa))
               end do
            end do
            Dh(h) = Kab*s
         end do
         do lk = 0, lmaxa_used
            if (nq(lk) .eq. 0) cycle
            n = L + lk; nhk = nherm(lk)
            do q0 = 0, nqp(lk) - 1, NB
               call lanes_setup(lk, q0, p, Pc, schw, auxb, cut, .false., auxb, 0.0d0, al, X, Y, Z, T_, lam)
               call boys_lanes(n, T_, F)
               call rtab_lanes(n, al, X, Y, Z, F, B0, B1)
               do h2 = 0, nhk - 1
                  acc = 0.0d0
                  do h = 0, nhL - 1
                     d = Dh(h)
                     acc = acc + d*B0(:, sumtab(L,lk)%s(h*nhk + h2))
                  end do
                  gp = gbase(lk) + int(h2,8)*nqp(lk) + q0
                  G(gp:gp+NB-1) = G(gp:gp+NB-1) + lam*acc
               end do
            end do
         end do
      end do
   end do
end subroutine

subroutine mdj_bfinal(G, bvec) bind(C, name='mdj_bfinal')
   real(8), intent(in) :: G(0:*)
   real(8), intent(inout) :: bvec(0:*)
   integer :: l, nh, ns, q, k, gq, s, h
   integer(8) :: ao
   real(8) :: v
   do l = 0, lmaxa_used
      nh = nherm(l); ns = nfun(l)
      do q = 0, nq(l) - 1
         k = qt(l)%shell(q); gq = qt(l)%prim(q)
         ao = aoff_of(k, gq)
         do s = 0, ns - 1
            v = 0.0d0
            do h = 0, nh - 1
               v = v + ax_A(ao + s*nh + h)*G(gbase(l) + int(h,8)*nqp(l) + q)
            end do
            bvec(ax_foff(k) + s) = bvec(ax_foff(k) + s) + v
         end do
      end do
   end do
end subroutine

subroutine mdj_jprep(c, Hc) bind(C, name='mdj_jprep')
   real(8), intent(in) :: c(0:*)
   real(8), intent(out) :: Hc(0:*)
   integer :: l, nh, ns, q, k, g, s, h
   integer(8) :: ao
   real(8) :: v
   Hc(0:gsize2-1) = 0.0d0
   do l = 0, lmaxa_used
      nh = nherm(l); ns = nfun(l)
      do q = 0, nq(l) - 1
         k = qt(l)%shell(q); g = qt(l)%prim(q)
         ao = aoff_of(k, g)
         do h = 0, nh - 1
            v = 0.0d0
            do s = 0, ns - 1
               v = v + ax_A(ao + s*nh + h)*c(ax_foff(k) + s)
            end do
            Hc(gbase(l) + int(h,8)*nqp(l) + q) = v
         end do
      end do
   end do
end subroutine

subroutine mdj_jpass_pair(ish, jsh, Hc, schw, auxb, cut0, cb, cut, Jsph)
   integer(c_int), intent(in) :: ish, jsh
   real(8), intent(in) :: Hc(0:*), schw, auxb(0:*), cut0, cb(0:*), cut
   real(8), intent(out) :: Jsph(0:*)
   type(pair_t) :: Pr
   integer :: li, lj, L, nci, ncj, nhL, pa, pb, h, o, t, u, v, bb, aa, lk, n, nhk, q0, h2
   integer :: ix(0:NCO-1), iy(0:NCO-1), iz(0:NCO-1), jx(0:NCO-1), jy(0:NCO-1), jz(0:NCO-1)
   real(8) :: Jc(0:NCO*NCO-1), V_(0:NHP-1), AB2, p, Kab, Pc(3), s
   real(8) :: Ex(0:EI_T,0:EI_IJ,0:EI_IJ), Ey(0:EI_T,0:EI_IJ,0:EI_IJ), Ez(0:EI_T,0:EI_IJ,0:EI_IJ)
   real(8) :: B0(0:NB-1,0:NHMAX-1), B1(0:NB-1,0:NHMAX-1), F(0:NB-1,0:NMAX), W(0:NB-1,0:NHA-1)
   real(8) :: al(0:NB-1), X(0:NB-1), Y(0:NB-1), Z(0:NB-1), T_(0:NB-1), lam(0:NB-1), acc(0:NB-1)
   integer(8) :: hp
   call pair_setup(ish, jsh, Pr)
   li = Pr%li; lj = Pr%lj; L = li + lj; nci = ncart(li); ncj = ncart(lj); nhL = nherm(L)
   Jc(0:nci*ncj-1) = 0.0d0
   AB2 = pair_ab2(Pr)
   call cart_lists(li, lj, ix, iy, iz, jx, jy, jz)
   do pa = 0, Pr%ni - 1
      do pb = 0, Pr%nj - 1
         call pair_hermite_setup(Pr, pa, pb, AB2, p, Kab, Pc)
         if (abs(Kab)*(PI/p)**1.5d0 .lt. SCREEN_PRIM) cycle
         V_(0:nhL-1) = 0.0d0
         do lk = 0, lmaxa_used
            if (nq(lk) .eq. 0) cycle
            n = L + lk; nhk = nherm(lk)
            do q0 = 0, nqp(lk) - 1, NB
               call lanes_setup(lk, q0, p, Pc, schw, cb, cut, .true., auxb, cut0, al, X, Y, Z, T_, lam)
               if (.not. any_lane(lam)) cycle
               call boys_lanes(n, T_, F)
               call rtab_lanes(n, al, X, Y, Z, F, B0, B1)
               do h2 = 0, nhk - 1
                  hp = gbase(lk) + int(h2,8)*nqp(lk) + q0
                  W(:,h2) = lam*Hc(hp:hp+NB-1)
               end do
               do h = 0, nhL - 1
                  acc = 0.0d0
                  do h2 = 0, nhk - 1
                     acc = acc + W(:,h2)*B0(:, sumtab(L,lk)%s(h*nhk + h2))
                  end do
                  s = 0.0d0
                  do v = 0, NB - 1
                     s = s + acc(v)
                  end do
                  V_(h) = V_(h) + s
               end do
            end do
         end do
         call herm1d(li, lj, p, Pc(1)-Pr%A(1), Pc(1)-Pr%B(1), Ex)
         call herm1d(li, lj, p, Pc(2)-Pr%A(2), Pc(2)-Pr%B(2), Ey)
         call herm1d(li, lj, p, Pc(3)-Pr%A(3), Pc(3)-Pr%B(3), Ez)
         do bb = 0, ncj - 1
            do aa = 0, nci - 1
               s = 0.0d0
               do h = 0, nhL - 1
                  o = hoff(h,L); t = o/(DD*DD); u = mod(o/DD, DD); v = mod(o, DD)
                  if (t .gt. ix(aa)+jx(bb) .or. u .gt. iy(aa)+jy(bb) .or. v .gt. iz(aa)+jz(bb)) cycle
                  s = s + V_(h)*Ex(t,jx(bb),ix(aa))*Ey(u,jy(bb),iy(aa))*Ez(v,jz(bb),iz(aa))
               end do
               Jc(bb*nci + aa) = Jc(bb*nci + aa) + Kab*s
            end do
         end do
      end do
   end do
   call cart2sph_blk(li, lj, Jc, Jsph)
end subroutine

subroutine mdj_bpass_multi(ish, jsh, Dm, ldD, nden, schw, auxb, cut, G, ldG)
   integer(c_int), intent(in) :: ish, jsh, ldD, nden
   integer(c_long), intent(in) :: ldG
   real(8), intent(in) :: Dm(0:*), schw, auxb(0:*), cut
   real(8), intent(inout) :: G(0:*)
   type(pair_t) :: Pr
   integer :: li, lj, L, nci, ncj, nhL, pa, pb, h, o, t, u, v, bb, aa, lk, n, nhk, q0, h2, b, k
   integer :: ix(0:NCO-1), iy(0:NCO-1), iz(0:NCO-1), jx(0:NCO-1), jy(0:NCO-1), jz(0:NCO-1)
   real(8) :: dmax, AB2, p, Kab, Pc(3), e, d
   real(8) :: Ex(0:EI_T,0:EI_IJ,0:EI_IJ), Ey(0:EI_T,0:EI_IJ,0:EI_IJ), Ez(0:EI_T,0:EI_IJ,0:EI_IJ)
   real(8) :: B0(0:NB-1,0:NHMAX-1), B1(0:NB-1,0:NHMAX-1), F(0:NB-1,0:NMAX)
   real(8) :: al(0:NB-1), X(0:NB-1), Y(0:NB-1), Z(0:NB-1), T_(0:NB-1), lam(0:NB-1)
   real(8), allocatable :: Dc(:,:), Dh(:,:), acc(:,:)
   integer(8) :: gp
   call pair_setup(ish, jsh, Pr)
   li = Pr%li; lj = Pr%lj; L = li + lj; nci = ncart(li); ncj = ncart(lj); nhL = nherm(L)
   allocate(Dc(0:nci*ncj-1, 0:nden-1), Dh(0:nhL-1, 0:nden-1), acc(0:NB-1, 0:nden-1))
   dmax = 0.0d0
   do b = 0, nden - 1
      call to_cart(li, lj, Dm(int(b,8)*ldD), nfun(li), Dc(:,b))
      do k = 0, nci*ncj - 1
         dmax = max(dmax, abs(Dc(k,b)))
      end do
   end do
   if (dmax .eq. 0.0d0) return
   AB2 = pair_ab2(Pr)
   call cart_lists(li, lj, ix, iy, iz, jx, jy, jz)
   do pa = 0, Pr%ni - 1
      do pb = 0, Pr%nj - 1
         call pair_hermite_setup(Pr, pa, pb, AB2, p, Kab, Pc)
         if (abs(Kab)*dmax*(PI/p)**1.5d0 .lt. SCREEN_PRIM) cycle
         call herm1d(li, lj, p, Pc(1)-Pr%A(1), Pc(1)-Pr%B(1), Ex)
         call herm1d(li, lj, p, Pc(2)-Pr%A(2), Pc(2)-Pr%B(2), Ey)
         call herm1d(li, lj, p, Pc(3)-Pr%A(3), Pc(3)-Pr%B(3), Ez)
         do h = 0, nhL - 1
            o = hoff(h,L); t = o/(DD*DD); u = mod(o/DD, DD); v = mod(o, DD)
            Dh(h,:) = 0.0d0
            do bb = 0, ncj - 1
               do aa = 0, nci - 1
                  if (t .gt. ix(aa)+jx(bb) .or. u .gt. iy(aa)+jy(bb) .or. v .gt. iz(aa)+jz(bb)) cycle
                  e = Kab*Ex(t,jx(bb),ix(aa))*Ey(u,jy(bb),iy(aa))*Ez(v,jz(bb),iz(aa))
                  do b = 0, nden - 1
                     Dh(h,b) = Dh(h,b) + e*Dc(bb*nci + aa, b)
                  end do
               end do
            end do
         end do
         do lk = 0, lmaxa_used
            if (nq(lk) .eq. 0) cycle
            n = L + lk; nhk = nherm(lk)
            do q0 = 0, nqp(lk) - 1, NB
               call lanes_setup(lk, q0, p, Pc, schw, auxb, cut, .false., auxb, 0.0d0, al, X, Y, Z, T_, lam)
               call boys_lanes(n, T_, F)
               call rtab_lanes(n, al, X, Y, Z, F, B0, B1)
               do h2 = 0, nhk - 1
                  acc = 0.0d0
                  do h = 0, nhL - 1
                     do b = 0, nden - 1
                        d = Dh(h,b)
                        acc(:,b) = acc(:,b) + d*B0(:, sumtab(L,lk)%s(h*nhk + h2))
                     end do
                  end do
                  do b = 0, nden - 1
                     gp = int(b,8)*ldG + gbase(lk) + int(h2,8)*nqp(lk) + q0
                     G(gp:gp+NB-1) = G(gp:gp+NB-1) + lam*acc(:,b)
                  end do
               end do
            end do
         end do
      end do
   end do
end subroutine

subroutine mdj_jpass_multi(ish, jsh, Hc, ldH, nden, schw, auxb, cut0, cb, cut, Jsph, ldJ)
   integer(c_int), intent(in) :: ish, jsh, nden, ldJ
   integer(c_long), intent(in) :: ldH
   real(8), intent(in) :: Hc(0:*), schw, auxb(0:*), cut0, cb(0:*), cut
   real(8), intent(inout) :: Jsph(0:*)
   type(pair_t) :: Pr
   integer :: li, lj, L, nci, ncj, nhL, pa, pb, h, o, t, u, v, bb, aa, lk, n, nhk, q0, h2, b
   integer :: ix(0:NCO-1), iy(0:NCO-1), iz(0:NCO-1), jx(0:NCO-1), jy(0:NCO-1), jz(0:NCO-1)
   real(8) :: AB2, p, Kab, Pc(3), e, s
   real(8) :: Ex(0:EI_T,0:EI_IJ,0:EI_IJ), Ey(0:EI_T,0:EI_IJ,0:EI_IJ), Ez(0:EI_T,0:EI_IJ,0:EI_IJ)
   real(8) :: B0(0:NB-1,0:NHMAX-1), B1(0:NB-1,0:NHMAX-1), F(0:NB-1,0:NMAX)
   real(8) :: al(0:NB-1), X(0:NB-1), Y(0:NB-1), Z(0:NB-1), T_(0:NB-1), lam(0:NB-1), acc(0:NB-1)
   real(8), allocatable :: Jc(:,:), V_(:,:), W(:,:,:)
   integer(8) :: hp
   call pair_setup(ish, jsh, Pr)
   li = Pr%li; lj = Pr%lj; L = li + lj; nci = ncart(li); ncj = ncart(lj); nhL = nherm(L)
   allocate(Jc(0:nci*ncj-1, 0:nden-1), V_(0:nhL-1, 0:nden-1), W(0:NB-1, 0:NHA-1, 0:nden-1))
   Jc = 0.0d0
   AB2 = pair_ab2(Pr)
   call cart_lists(li, lj, ix, iy, iz, jx, jy, jz)
   do pa = 0, Pr%ni - 1
      do pb = 0, Pr%nj - 1
         call pair_hermite_setup(Pr, pa, pb, AB2, p, Kab, Pc)
         if (abs(Kab)*(PI/p)**1.5d0 .lt. SCREEN_PRIM) cycle
         V_ = 0.0d0
         do lk = 0, lmaxa_used
            if (nq(lk) .eq. 0) cycle
            n = L + lk; nhk = nherm(lk)
            do q0 = 0, nqp(lk) - 1, NB
               call lanes_setup(lk, q0, p, Pc, schw, cb, cut, .true., auxb, cut0, al, X, Y, Z, T_, lam)
               if (.not. any_lane(lam)) cycle
               call boys_lanes(n, T_, F)
               call rtab_lanes(n, al, X, Y, Z, F, B0, B1)
               do b = 0, nden - 1
                  do h2 = 0, nhk - 1
                     hp = int(b,8)*ldH + gbase(lk) + int(h2,8)*nqp(lk) + q0
                     W(:,h2,b) = lam*Hc(hp:hp+NB-1)
                  end do
               end do
               do h = 0, nhL - 1
                  do b = 0, nden - 1
                     acc = 0.0d0
                     do h2 = 0, nhk - 1
                        acc = acc + W(:,h2,b)*B0(:, sumtab(L,lk)%s(h*nhk + h2))
                     end do
                     s = 0.0d0
                     do v = 0, NB - 1
                        s = s + acc(v)
                     end do
                     V_(h,b) = V_(h,b) + s
                  end do
               end do
            end do
         end do
         call herm1d(li, lj, p, Pc(1)-Pr%A(1), Pc(1)-Pr%B(1), Ex)
         call herm1d(li, lj, p, Pc(2)-Pr%A(2), Pc(2)-Pr%B(2), Ey)
         call herm1d(li, lj, p, Pc(3)-Pr%A(3), Pc(3)-Pr%B(3), Ez)
         do bb = 0, ncj - 1
            do aa = 0, nci - 1
               do h = 0, nhL - 1
                  o = hoff(h,L); t = o/(DD*DD); u = mod(o/DD, DD); v = mod(o, DD)
                  if (t .gt. ix(aa)+jx(bb) .or. u .gt. iy(aa)+jy(bb) .or. v .gt. iz(aa)+jz(bb)) cycle
                  e = Kab*Ex(t,jx(bb),ix(aa))*Ey(u,jy(bb),iy(aa))*Ez(v,jz(bb),iz(aa))
                  do b = 0, nden - 1
                     Jc(bb*nci + aa, b) = Jc(bb*nci + aa, b) + e*V_(h,b)
                  end do
               end do
            end do
         end do
      end do
   end do
   do b = 0, nden - 1
      call cart2sph_blk(li, lj, Jc(:,b), Jsph(int(b,8)*ldJ))
   end do
end subroutine

subroutine mdj_b3c_pair(ish, jsh, schw, auxb, cut, B, wk)
   integer(c_int), intent(in) :: ish, jsh
   real(8), intent(in) :: schw, auxb(0:*), cut
   real(8), intent(out) :: B(0:*)
   real(8), intent(inout) :: wk(0:*)
   type(pair_t) :: Pr
   integer :: li, lj, L, nci, ncj, nhL, nab, di, dj, pa, pb, h, o, t, u, v, bb, aa, lk, n, nhk, ns, cur, q0, k, h2, f, nn, m, e2
   integer :: ix(0:NCO-1), iy(0:NCO-1), iz(0:NCO-1), jx(0:NCO-1), jy(0:NCO-1), jz(0:NCO-1)
   integer(8) :: nf, ao, KK
   real(8) :: a, bx, p, Kab, Pc(3), AB2, e, w, Rg(0:NHP-1)
   real(8) :: Ex(0:EI_T,0:EI_IJ,0:EI_IJ), Ey(0:EI_T,0:EI_IJ,0:EI_IJ), Ez(0:EI_T,0:EI_IJ,0:EI_IJ)
   real(8) :: B0(0:NB-1,0:NHMAX-1), B1(0:NB-1,0:NHMAX-1), F_(0:NB-1,0:NMAX)
   real(8) :: al(0:NB-1), X(0:NB-1), Y(0:NB-1), Z(0:NB-1), T_(0:NB-1), lam(0:NB-1)
   real(8) :: Em(0:NCO*NCO*NHP-1)
   real(8) :: V_(0:NHP*(2*LMAXA+1+16)-1)
   call pair_setup(ish, jsh, Pr)
   nf = mdj_nauxf()
   li = Pr%li; lj = Pr%lj; L = li + lj; nci = ncart(li); ncj = ncart(lj); nhL = nherm(L); nab = nci*ncj
   di = nfun(li); dj = nfun(lj)
   do k = 0, naux - 1
      if (schw*auxb(k) .ge. cut) wk(int(ax_foff(k),8)*nab : int(ax_foff(k),8)*nab + int(nab,8)*nfun(ax_l(k)) - 1) = 0.0d0
   end do
   AB2 = pair_ab2(Pr)
   call cart_lists(li, lj, ix, iy, iz, jx, jy, jz)
   do pa = 0, Pr%ni - 1
      do pb = 0, Pr%nj - 1
         a = m_env(Pr%pe_i + pa); bx = m_env(Pr%pe_j + pb); p = a + bx
         Kab = exp(-a*bx/p*AB2)*m_env(Pr%pc_i + pa)*m_env(Pr%pc_j + pb)
         if (abs(Kab)*(PI/p)**1.5d0 .lt. SCREEN_PRIM) cycle
         Pc = (a*Pr%A + bx*Pr%B)/p
         call herm1d(li, lj, p, Pc(1)-Pr%A(1), Pc(1)-Pr%B(1), Ex)
         call herm1d(li, lj, p, Pc(2)-Pr%A(2), Pc(2)-Pr%B(2), Ey)
         call herm1d(li, lj, p, Pc(3)-Pr%A(3), Pc(3)-Pr%B(3), Ez)
         do h = 0, nhL - 1
            o = hoff(h,L); t = o/(DD*DD); u = mod(o/DD, DD); v = mod(o, DD)
            do bb = 0, ncj - 1
               do aa = 0, nci - 1
                  e = 0.0d0
                  if (t .le. ix(aa)+jx(bb) .and. u .le. iy(aa)+jy(bb) .and. v .le. iz(aa)+jz(bb)) &
                     e = Kab*Ex(t,jx(bb),ix(aa))*Ey(u,jy(bb),iy(aa))*Ez(v,jz(bb),iz(aa))
                  Em(h*nab + bb*nci + aa) = e
               end do
            end do
         end do
         do lk = 0, lmaxa_used
            if (nq(lk) .eq. 0) cycle
            n = L + lk; nhk = nherm(lk); ns = nfun(lk); cur = -1
            do q0 = 0, nqp(lk) - 1, NB
               call lanes_setup(lk, q0, p, Pc, schw, auxb, cut, .false., auxb, 0.0d0, al, X, Y, Z, T_, lam)
               if (.not. any_lane(lam)) cycle
               call boys_lanes(n, T_, F_)
               call rtab_lanes(n, al, X, Y, Z, F_, B0, B1)
               do v = 0, NB - 1
                  if (lam(v) .eq. 0.0d0) cycle
                  k = qt(lk)%shell(q0 + v)
                  if (k .ne. cur) then
                     if (cur .ge. 0) call b3c_flush(nab, nhL, ns, Em, V_, wk(int(ax_foff(cur),8)*nab))
                     cur = k
                     V_(0:nhL*ns-1) = 0.0d0
                  end if
                  ao = aoff_of(k, qt(lk)%prim(q0 + v))
                  do h2 = 0, nhk - 1
                     do h = 0, nhL - 1
                        Rg(h) = lam(v)*B0(v, sumtab(L,lk)%s(h*nhk + h2))
                     end do
                     do f = 0, ns - 1
                        w = ax_A(ao + f*nhk + h2)
                        if (w .eq. 0.0d0) cycle
                        V_(f*nhL : f*nhL + nhL - 1) = V_(f*nhL : f*nhL + nhL - 1) + w*Rg(0:nhL-1)
                     end do
                  end do
               end do
            end do
            if (cur .ge. 0) call b3c_flush(nab, nhL, ns, Em, V_, wk(int(ax_foff(cur),8)*nab))
         end do
      end do
   end do
   do k = 0, naux - 1
      if (schw*auxb(k) .lt. cut) then
         do f = 0, nfun(ax_l(k)) - 1
            do e2 = 0, di*dj - 1
               B(ax_foff(k) + f + nf*e2) = 0.0d0
            end do
         end do
         cycle
      end if
      do f = 0, nfun(ax_l(k)) - 1
         KK = ax_foff(k) + f
         call blk(wk(KK*nab))
      end do
   end do
contains
   subroutine blk(Jc)
      real(8), intent(in) :: Jc(0:*)
      real(8) :: tmp(0:NCO*NCO-1), s
      do bb = 0, ncj - 1
         do m = 0, di - 1
            s = 0.0d0
            do aa = 0, nci - 1
               s = s + c2s(li)%r(m,aa)*Jc(bb*nci + aa)
            end do
            tmp(bb*di + m) = s
         end do
      end do
      do nn = 0, dj - 1
         do m = 0, di - 1
            s = 0.0d0
            do bb = 0, ncj - 1
               s = s + tmp(bb*di + m)*c2s(lj)%r(nn,bb)
            end do
            B(KK + nf*(nn*di + m)) = s
         end do
      end do
   end subroutine
end subroutine

subroutine b3c_flush(nab, nhL, ns, Em, V, Bc)
   integer, intent(in) :: nab, nhL, ns
   real(8), intent(in) :: Em(0:*), V(0:*)
   real(8), intent(inout) :: Bc(0:*)
   integer :: f, h
   real(8) :: vh
   do f = 0, ns - 1
      do h = 0, nhL - 1
         vh = V(f*nhL + h)
         if (vh .eq. 0.0d0) cycle
         Bc(f*nab : f*nab + nab - 1) = Bc(f*nab : f*nab + nab - 1) + Em(h*nab : h*nab + nab - 1)*vh
      end do
   end do
end subroutine

end module mod_mdj_coulomb
