! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! RI-J Hermite kernel, first derivatives (see mod_mdj_data, mod_mdj_deriv): the nuclear

module mod_mdj_grad
use mod_mdj_data
use mod_mdj_kernels
use mod_mdj_deriv
implicit none
private
public :: mdj_grad_pair, mdj_jx_pair

real(8), allocatable, save :: jx_E6(:), jx_Kacc(:)
logical, allocatable, save :: jx_kt(:)
integer, allocatable, save :: jx_klist(:)
integer, save :: jx_knat = 0
!$omp threadprivate(jx_E6, jx_Kacc, jx_kt, jx_klist, jx_knat)

contains

subroutine mdj_grad_pair(ish, jsh, Dm, Hc, schw, auxb, cut0, gA, gB, gC)
   integer(c_int), intent(in) :: ish, jsh
   real(8), intent(in) :: Dm(0:*), Hc(0:*), schw, auxb(0:*), cut0
   real(8), intent(out) :: gA(0:2), gB(0:2)
   real(8), intent(inout) :: gC(0:*)
   type(pair_t) :: Pr
   integer :: li, lj, L, L1, nci, ncj, nhL, nhL1, pa, pb, h, t, u, v, bb, aa, lk, n, nhk, q0, h2, d, at, k
   integer :: ic(0:2, 0:NCO-1), jc(0:2, 0:NCO-1), shx(0:2, 0:NHP-1), i3(0:2), j3(0:2)
   real(8) :: Dc(0:NCO*NCO-1), Dh(0:NHP-1), V_(0:NHP1-1), dmax, AB2, p, Kab, Pc(3), s, a, b, dcv, tA, tB, dh_
   real(8) :: Ex(0:EI_T,0:EI_IJ,0:EI_IJ), Ey(0:EI_T,0:EI_IJ,0:EI_IJ), Ez(0:EI_T,0:EI_IJ,0:EI_IJ)
   real(8) :: B0(0:NB-1,0:NHMAX-1), B1(0:NB-1,0:NHMAX-1), F(0:NB-1,0:NMAX), W(0:NB-1,0:NHA-1)
   real(8) :: Vl(0:NB-1,0:NHP1-1), uu(0:NB-1)
   real(8) :: al(0:NB-1), X(0:NB-1), Y(0:NB-1), Z(0:NB-1), T_(0:NB-1), lam(0:NB-1)
   integer(8) :: hp
   call pair_setup(ish, jsh, Pr)
   li = Pr%li; lj = Pr%lj; L = li + lj; L1 = L + 1; nci = ncart(li); ncj = ncart(lj)
   nhL = nherm(L); nhL1 = nherm(L1)
   gA = 0.0d0; gB = 0.0d0
   call to_cart(li, lj, Dm, nfun(li), Dc)
   dmax = 0.0d0
   do k = 0, nci*ncj - 1
      dmax = max(dmax, abs(Dc(k)))
   end do
   if (dmax .eq. 0.0d0) return
   do h = 0, nhL - 1
      t = htu(0,h); u = htu(1,h); v = htu(2,h)
      shx(0,h) = cid(t+1,u,v); shx(1,h) = cid(t,u+1,v); shx(2,h) = cid(t,u,v+1)
   end do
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
         do h = 0, nhL - 1
            t = htu(0,h); u = htu(1,h); v = htu(2,h)
            s = 0.0d0
            do bb = 0, ncj - 1
               do aa = 0, nci - 1
                  if (t .gt. ic(0,aa)+jc(0,bb) .or. u .gt. ic(1,aa)+jc(1,bb) .or. v .gt. ic(2,aa)+jc(2,bb)) cycle
                  s = s + Dc(bb*nci + aa)*Ex(t,jc(0,bb),ic(0,aa))*Ey(u,jc(1,bb),ic(1,aa))*Ez(v,jc(2,bb),ic(2,aa))
               end do
            end do
            Dh(h) = Kab*s
         end do
         V_(0:nhL1-1) = 0.0d0
         do lk = 0, lmaxa_used
            if (nq(lk) .eq. 0) cycle
            n = L1 + lk; nhk = nherm(lk)
            do q0 = 0, nqp(lk) - 1, NB
               call lanes_setup(lk, q0, p, Pc, schw, auxb, cut0, .false., auxb, 0.0d0, al, X, Y, Z, T_, lam)
               if (.not. any_lane(lam)) cycle
               call boys_lanes(n, T_, F)
               call rtab_lanes(n, al, X, Y, Z, F, B0, B1)
               do h2 = 0, nhk - 1
                  hp = gbase(lk) + int(h2,8)*nqp(lk) + q0
                  W(:,h2) = lam*Hc(hp:hp+NB-1)
               end do
               do h = 0, nhL1 - 1
                  Vl(:,h) = 0.0d0
                  do h2 = 0, nhk - 1
                     Vl(:,h) = Vl(:,h) + W(:,h2)*B0(:, sumtab(L1,lk)%s(h*nhk + h2))
                  end do
                  s = 0.0d0
                  do v = 0, NB - 1
                     s = s + Vl(v,h)
                  end do
                  V_(h) = V_(h) + s
               end do
               do d = 0, 2
                  uu = 0.0d0
                  do h = 0, nhL - 1
                     dh_ = Dh(h)
                     uu = uu + dh_*Vl(:, shx(d,h))
                  end do
                  do v = 0, NB - 1
                     at = qt(lk)%atom(q0 + v)
                     if (at .ge. 0) gC(3*at + d) = gC(3*at + d) - uu(v)
                  end do
               end do
            end do
         end do
         do bb = 0, ncj - 1
            do aa = 0, nci - 1
               dcv = Dc(bb*nci + aa)*Kab
               if (dcv .eq. 0.0d0) cycle
               do d = 0, 2
                  i3 = ic(:,aa); j3 = jc(:,bb)
                  i3(d) = i3(d) + 1; tA = 2.0d0*a*ev3(i3, j3, Ex, Ey, Ez, V_); i3(d) = i3(d) - 1
                  if (i3(d) .gt. 0) then
                     i3(d) = i3(d) - 1; tA = tA - (i3(d) + 1)*ev3(i3, j3, Ex, Ey, Ez, V_); i3(d) = i3(d) + 1
                  end if
                  j3(d) = j3(d) + 1; tB = 2.0d0*b*ev3(i3, j3, Ex, Ey, Ez, V_); j3(d) = j3(d) - 1
                  if (j3(d) .gt. 0) then
                     j3(d) = j3(d) - 1; tB = tB - (j3(d) + 1)*ev3(i3, j3, Ex, Ey, Ez, V_); j3(d) = j3(d) + 1
                  end if
                  gA(d) = gA(d) + dcv*tA; gB(d) = gB(d) + dcv*tB
               end do
            end do
         end do
      end do
   end do
end subroutine

subroutine mdj_jx_pair(ish, jsh, Hc, schw, auxb, cut, nat, SA, SB, nK, Klist, SK)
   integer(c_int), intent(in) :: ish, jsh, nat
   real(8), intent(in) :: Hc(0:*), schw, auxb(0:*), cut
   real(8), intent(out) :: SA(0:*), SB(0:*), SK(0:*)
   integer(c_int), intent(out) :: nK, Klist(0:*)
   type(pair_t) :: Pr
   type(term_t) :: T4(0:15)
   integer :: li, lj, L, nci, ncj, nab, di, dj, nh1, pa, pb, aa, bb, ab, c, nt, k, KK, x, h, nk_
   integer :: ic(0:2, 0:NCO-1), jc(0:2, 0:NCO-1)
   integer(8) :: need, e0, eb0, es0, ro
   real(8) :: AB2, p, Kab, Pc(3), a, b, s, sa_, sb_
   real(8) :: Ex(0:EI_T,0:EI_IJ,0:EI_IJ), Ey(0:EI_T,0:EI_IJ,0:EI_IJ), Ez(0:EI_T,0:EI_IJ,0:EI_IJ)
   real(8) :: Acc(0:NCO*NCO-1, 0:2), Bcc(0:NCO*NCO-1, 0:2), Vtot(0:NHP1-1)
   call pair_setup(ish, jsh, Pr)
   li = Pr%li; lj = Pr%lj; L = li + lj; nci = ncart(li); ncj = ncart(lj); nab = nci*ncj
   di = nfun(li); dj = nfun(lj)
   nh1 = nherm(L + 1)
   need = int(9,8)*nab*nh1
   if (.not. allocated(jx_E6)) then
      allocate(jx_E6(0:need-1))
   else if (need .gt. size(jx_E6, kind=8)) then
      deallocate(jx_E6); allocate(jx_E6(0:need-1))
   end if
   if (.not. allocated(jx_Kacc)) then
      allocate(jx_Kacc(0:int(nat,8)*3*max(225,nab)-1)); jx_Kacc = 0.0d0
   else if (int(nat,8)*3*nab .gt. size(jx_Kacc, kind=8)) then
      deallocate(jx_Kacc); allocate(jx_Kacc(0:int(nat,8)*3*max(225,nab)-1)); jx_Kacc = 0.0d0
      if (allocated(jx_kt)) jx_kt = .false.
   end if
   if (nat .gt. jx_knat) then
      if (allocated(jx_kt)) deallocate(jx_kt, jx_klist)
      allocate(jx_kt(0:nat-1), jx_klist(0:nat-1)); jx_kt = .false.; jx_knat = nat
   end if
   e0 = 0; eb0 = int(3,8)*nab*nh1; es0 = int(6,8)*nab*nh1
   Acc = 0.0d0; Bcc = 0.0d0
   nk_ = 0
   AB2 = pair_ab2(Pr)
   do aa = 0, nci - 1
      call cart_xyz(li, aa, ic(0,aa), ic(1,aa), ic(2,aa))
   end do
   do bb = 0, ncj - 1
      call cart_xyz(lj, bb, jc(0,bb), jc(1,bb), jc(2,bb))
   end do
   call vat_prepare(nat, nh1)
   do pa = 0, Pr%ni - 1
      do pb = 0, Pr%nj - 1
         call pair_hermite_setup(Pr, pa, pb, AB2, p, Kab, Pc)
         if (abs(Kab)*(PI/p)**1.5d0 .lt. SCREEN_PRIM) cycle
         a = m_env(Pr%pe_i + pa); b = m_env(Pr%pe_j + pb)
         call herm1d(li + 1, lj + 1, p, Pc(1)-Pr%A(1), Pc(1)-Pr%B(1), Ex)
         call herm1d(li + 1, lj + 1, p, Pc(2)-Pr%A(2), Pc(2)-Pr%B(2), Ey)
         call herm1d(li + 1, lj + 1, p, Pc(3)-Pr%A(3), Pc(3)-Pr%B(3), Ez)
         jx_E6(0:need-1) = 0.0d0
         do bb = 0, ncj - 1
            do aa = 0, nci - 1
               ab = bb*nci + aa
               do c = 0, 5
                  nt = op_terms(T4, ops_jx(c), ic(:,aa), jc(:,bb), a, b)
                  if (c .lt. 3) then
                     ro = e0 + (int(c,8)*nab + ab)*nh1
                  else
                     ro = eb0 + (int(c-3,8)*nab + ab)*nh1
                  end if
                  call add_terms(jx_E6(ro), nh1, T4, nt, ic(:,aa), jc(:,bb), Kab, Ex, Ey, Ez)
               end do
            end do
         end do
         jx_E6(es0 : es0 + int(3,8)*nab*nh1 - 1) = jx_E6(e0 : e0 + int(3,8)*nab*nh1 - 1) &
                                                + jx_E6(eb0 : eb0 + int(3,8)*nab*nh1 - 1)
         call vat_accumulate(L + 1, Hc, p, Pc, schw, auxb, cut)
         Vtot(0:nh1-1) = 0.0d0
         do k = 0, vt_nlist - 1
            KK = vt_list(k)
            do h = 0, nh1 - 1
               Vtot(h) = Vtot(h) + vt_V(int(KK,8)*nh1 + h)
            end do
            if (.not. jx_kt(KK)) then
               jx_kt(KK) = .true.; jx_klist(nk_) = KK; nk_ = nk_ + 1
               jx_Kacc(int(KK,8)*3*nab : int(KK,8)*3*nab + 3*nab - 1) = 0.0d0
            end if
            do x = 0, 2
               do ab = 0, nab - 1
                  ro = es0 + (int(x,8)*nab + ab)*nh1
                  s = 0.0d0
                  do h = 0, nh1 - 1
                     s = s + jx_E6(ro + h)*vt_V(int(KK,8)*nh1 + h)
                  end do
                  jx_Kacc((int(KK,8)*3 + x)*nab + ab) = jx_Kacc((int(KK,8)*3 + x)*nab + ab) + s
               end do
            end do
         end do
         do x = 0, 2
            do ab = 0, nab - 1
               sa_ = 0.0d0; sb_ = 0.0d0
               do h = 0, nh1 - 1
                  sa_ = sa_ + jx_E6(e0 + (int(x,8)*nab + ab)*nh1 + h)*Vtot(h)
                  sb_ = sb_ + jx_E6(eb0 + (int(x,8)*nab + ab)*nh1 + h)*Vtot(h)
               end do
               Acc(ab,x) = Acc(ab,x) + sa_; Bcc(ab,x) = Bcc(ab,x) + sb_
            end do
         end do
         call vat_clear()
      end do
   end do
   do x = 0, 2
      call cart2sph_blk(li, lj, Acc(:,x), SA(int(x,8)*di*dj))
      call cart2sph_blk(li, lj, Bcc(:,x), SB(int(x,8)*di*dj))
   end do
   do k = 0, nk_ - 1
      KK = jx_klist(k)
      Klist(k) = KK
      do x = 0, 2
         call cart2sph_blk(li, lj, jx_Kacc((int(KK,8)*3 + x)*nab), SK((int(k,8)*3 + x)*di*dj))
      end do
      jx_kt(KK) = .false.
   end do
   nK = nk_
end subroutine

end module mod_mdj_grad
