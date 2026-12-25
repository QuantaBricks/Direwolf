! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! RI-J three-centre Coulomb work in the Hermite (McMurchie-Davidson) form, the

module mod_mdj_data
use iso_c_binding
implicit none
public

integer, parameter :: LMAXO = 4
integer, parameter :: LMAXA = 6
integer, parameter :: LMAXP = 2*LMAXO
integer, parameter :: NMAX = LMAXP + LMAXA + 2
integer, parameter :: DD = NMAX + 1
integer, parameter :: NB = 8
real(8), parameter :: BH = 0.05d0, BTMAX = 40.0d0
integer, parameter :: BNT = int(BTMAX/BH) + 2, BNN = NMAX + 7
real(8), parameter :: SCREEN_PRIM = 1.0d-15
real(8), parameter :: LAMC = 34.986836655249725693d0
real(8), parameter :: PI = 3.14159265358979323846d0
integer, parameter :: NHMAX = (NMAX+1)*(NMAX+2)*(NMAX+3)/6
integer, parameter :: NCO = (LMAXO+1)*(LMAXO+2)/2
integer, parameter :: NHP = (LMAXP+1)*(LMAXP+2)*(LMAXP+3)/6
integer, parameter :: NHA = (LMAXA+1)*(LMAXA+2)*(LMAXA+3)/6
integer, parameter :: NHP1 = (LMAXP+2)*(LMAXP+3)*(LMAXP+4)/6, NHP2 = (LMAXP+3)*(LMAXP+4)*(LMAXP+5)/6

type c2s_t
   real(8), allocatable :: r(:,:)
end type
type qtab_t
   real(8), allocatable :: ex(:), cx(:), cy(:), cz(:)
   integer(c_int), allocatable :: shell(:), prim(:), atom(:)
end type
type stab_t
   integer, allocatable :: s(:)
end type
type op_t
   integer :: n, cen(2), dir(2)
end type

integer, save :: norb = 0, nbas_all = 0, naux = 0
logical, save :: pure = .true.
integer, allocatable, save :: m_atm(:,:), m_bas(:,:)
real(8), allocatable, save :: m_env(:)

real(8), save :: btab(0:BNN-1, 0:BNT-1)
logical, save :: btab_done = .false.
type(c2s_t), save :: c2s(0:LMAXA)
integer, save :: nfun(0:LMAXA)
integer, save :: hoff(0:NHMAX-1, 0:NMAX)
integer, save :: htu(0:2, 0:NHMAX-1)

integer, allocatable, save :: ax_first(:), ax_nprim(:), ax_l(:), ax_foff(:)
real(8), allocatable, save :: ax_exp(:), ax_cen(:,:), ax_A(:)
integer(8), allocatable, save :: ax_aoff(:)

integer, save :: lmaxa_used = 0, nq(0:LMAXA) = 0, nqp(0:LMAXA) = 0
integer(8), save :: gbase(0:LMAXA) = 0, gsize2 = 0
type(qtab_t), target, save :: qt(0:LMAXA)
integer, save :: cid(0:DD-1, 0:DD-1, 0:DD-1)
integer, save :: cdir(0:NHMAX-1), cp1(0:NHMAX-1), cp2(0:NHMAX-1), cmul(0:NHMAX-1)
type(stab_t), save :: sumtab(0:LMAXP+2, 0:LMAXA)

type(op_t), save :: ops_b1(0:6), ops_jx(0:5), ops_h(0:20)

interface
   function cint_common_fac_sp(l) bind(C, name='CINTcommon_fac_sp')
      import :: c_int, c_double
      integer(c_int), value :: l
      real(c_double) :: cint_common_fac_sp
   end function
   subroutine cint_gamma_inc_like(f, t, m) bind(C, name='gamma_inc_like')
      import :: c_int, c_double
      real(c_double) :: f(*)
      real(c_double), value :: t
      integer(c_int), value :: m
   end subroutine
   function c2s_fn(gsph, nket, gcart, l) bind(C)
      import :: c_ptr, c_int, c_double
      real(c_double) :: gsph(*), gcart(*)
      integer(c_int), value :: nket, l
      type(c_ptr) :: c2s_fn
   end function
end interface
type(c_funptr), bind(C, name='c2s_bra_sph') :: c2s_bra_sph(0:LMAXA)

contains

pure integer function ncart(l)
   integer, intent(in) :: l
   ncart = (l+1)*(l+2)/2
end function

pure integer function nherm(l)
   integer, intent(in) :: l
   nherm = (l+1)*(l+2)*(l+3)/6
end function

pure subroutine cart_xyz(l, k, x, y, z)
   integer, intent(in) :: l, k
   integer, intent(out) :: x, y, z
   integer :: c, lx, ly
   x = 0; y = 0; z = 0
   c = 0
   do lx = l, 0, -1
      do ly = l - lx, 0, -1
         if (c .eq. k) then
            x = lx; y = ly; z = l - lx - ly
            return
         end if
         c = c + 1
      end do
   end do
end subroutine

pure integer(8) function aoff_of(k, g)
   integer, intent(in) :: k, g
   aoff_of = ax_aoff(k) + int(g,8)*nfun(ax_l(k))*nherm(ax_l(k))
end function

integer(c_long) function mdj_nauxf() bind(C, name='mdj_nauxf')
   if (naux .gt. 0) then
      mdj_nauxf = int(ax_foff(naux-1), c_long) + nfun(ax_l(naux-1))
   else
      mdj_nauxf = 0
   end if
end function

integer(c_long) function mdj_init(atm, bas, nbas, norb_sh, env, puream)
   integer(c_int), intent(in) :: atm(6,*), bas(8,*), nbas, norb_sh, puream
   real(c_double), intent(in) :: env(*)
   integer :: l, nc, ns, k, n, s, t, u, v, o, np, fo, g, q, c, x, y, z, h, i, natm, nenv, lx
   integer(8) :: asz, ao
   real(8) :: gam, cg, val, e(0:LMAXA, 0:LMAXA)
   real(c_double), allocatable, target :: idm(:), outm(:)
   real(c_double), pointer :: rr(:)
   procedure(c2s_fn), pointer :: fp
   type(c_ptr) :: rp
   nbas_all = nbas; norb = norb_sh; pure = (puream .ne. 0)
   natm = 0; nenv = 0
   do i = 1, nbas
      natm = max(natm, bas(1,i) + 1)
      nenv = max(nenv, bas(6,i) + bas(3,i), bas(7,i) + bas(3,i)*bas(4,i))
   end do
   do i = 1, natm
      nenv = max(nenv, atm(2,i) + 3, atm(4,i) + 1)
   end do
   if (allocated(m_atm)) deallocate(m_atm, m_bas, m_env)
   allocate(m_atm(6,natm), m_bas(8,nbas), m_env(nenv))
   m_atm = atm(:,1:natm); m_bas = bas(:,1:nbas); m_env = env(1:nenv)
   if (.not. btab_done) then
      do k = 0, BNT - 1
         call cint_gamma_inc_like(btab(:,k), k*BH, BNN - 1)
      end do
      btab_done = .true.
   end if
   do l = 0, LMAXA
      nc = ncart(l); ns = merge(2*l+1, nc, pure)
      nfun(l) = ns
      if (allocated(c2s(l)%r)) deallocate(c2s(l)%r)
      allocate(c2s(l)%r(0:ns-1, 0:nc-1))
      c2s(l)%r = 0.0d0
      if (pure) then
         allocate(idm(nc*nc), outm(nc*ns))
         idm = 0.0d0; outm = 0.0d0
         do k = 0, nc - 1
            idm(k*nc + k + 1) = 1.0d0
         end do
         call c_f_procpointer(c2s_bra_sph(l), fp)
         rp = fp(outm, int(nc, c_int), idm, int(l, c_int))
         call c_f_pointer(rp, rr, [nc*ns])
         do k = 0, nc - 1
            do s = 0, ns - 1
               c2s(l)%r(s,k) = cint_common_fac_sp(int(l, c_int))*rr(k*ns + s + 1)
            end do
         end do
         deallocate(idm, outm)
      else
         do k = 0, nc - 1
            c2s(l)%r(k,k) = cint_common_fac_sp(int(l, c_int))
         end do
      end if
   end do
   do n = 0, NMAX
      k = 0
      do s = 0, n
         do t = s, 0, -1
            do u = s - t, 0, -1
               v = s - t - u
               hoff(k,n) = t*DD*DD + u*DD + v
               k = k + 1
            end do
         end do
      end do
   end do
   do k = 0, NHMAX - 1
      o = hoff(k,NMAX)
      htu(:,k) = [o/(DD*DD), mod(o/DD, DD), mod(o, DD)]
   end do
   naux = nbas_all - norb
   if (allocated(ax_first)) deallocate(ax_first, ax_nprim, ax_l, ax_foff, ax_aoff)
   allocate(ax_first(0:max(naux,1)-1), ax_nprim(0:max(naux,1)-1), ax_l(0:max(naux,1)-1), &
            ax_foff(0:max(naux,1)-1), ax_aoff(0:max(naux,1)))
   mdj_init = -1
   np = 0; fo = 0
   do k = 0, naux - 1
      l = bas(2, norb+k+1)
      if (bas(4, norb+k+1) .ne. 1 .or. l .gt. LMAXA) return
      ax_first(k) = np; ax_nprim(k) = bas(3, norb+k+1); ax_l(k) = l; ax_foff(k) = fo
      np = np + bas(3, norb+k+1); fo = fo + nfun(l)
   end do
   do i = 1, norb
      if (bas(4,i) .ne. 1 .or. bas(2,i) .gt. LMAXO) return
   end do
   asz = 0
   do k = 0, naux - 1
      ax_aoff(k) = asz
      asz = asz + int(ax_nprim(k),8)*nfun(ax_l(k))*nherm(ax_l(k))
   end do
   ax_aoff(max(naux,0)) = asz
   if (allocated(ax_exp)) deallocate(ax_exp, ax_cen, ax_A)
   allocate(ax_exp(0:max(np,1)-1), ax_cen(3,0:max(np,1)-1), ax_A(0:max(asz,1_8)-1))
   ax_A = 0.0d0
   ao = 0
   do k = 0, naux - 1
      l = ax_l(k); nc = ncart(l); ns = nfun(l)
      do g = 0, ax_nprim(k) - 1
         q = ax_first(k) + g
         gam = env(bas(6, norb+k+1) + g + 1); cg = env(bas(7, norb+k+1) + g + 1)
         ax_exp(q) = gam
         ax_cen(:,q) = env(atm(2, bas(1, norb+k+1)+1)+1 : atm(2, bas(1, norb+k+1)+1)+3)
         e = 0.0d0
         e(0,0) = 1.0d0
         do i = 1, l
            do t = 0, i
               val = 0.0d0
               if (t .gt. 0) val = 0.5d0/gam*e(i-1,t-1)
               if (t+1 .le. i-1) val = val + (t+1)*e(i-1,t+1)
               e(i,t) = val
            end do
         end do
         do c = 0, nc - 1
            call cart_xyz(l, c, x, y, z)
            do h = 0, nherm(l) - 1
               o = hoff(h,l); t = o/(DD*DD); u = mod(o/DD, DD); v = mod(o, DD)
               if (t .gt. x .or. u .gt. y .or. v .gt. z) cycle
               val = cg*e(x,t)*e(y,u)*e(z,v)*merge(-1.0d0, 1.0d0, iand(t+u+v, 1) .eq. 1)
               if (val .eq. 0.0d0) cycle
               do s = 0, ns - 1
                  ax_A(ao + s*nherm(l) + h) = ax_A(ao + s*nherm(l) + h) + c2s(l)%r(s,c)*val
               end do
            end do
         end do
         ao = ao + int(ns,8)*nherm(l)
      end do
   end do
   call lanes_init()
   call ops_init()
   mdj_init = gsize2
contains
   subroutine lanes_init()
      integer :: L_, lk, nh, nk, h2, o1, o2
      cid = 0; cdir = 0; cp1 = 0; cp2 = 0; cmul = 0
      do k = 0, NHMAX - 1
         cid(htu(0,k), htu(1,k), htu(2,k)) = k
      end do
      do k = 1, NHMAX - 1
         t = htu(0,k); u = htu(1,k); v = htu(2,k)
         if (t .gt. 0) then
            cdir(k) = 0; cmul(k) = t-1; cp1(k) = cid(t-1,u,v)
            if (t .gt. 1) cp2(k) = cid(t-2,u,v)
         else if (u .gt. 0) then
            cdir(k) = 1; cmul(k) = u-1; cp1(k) = cid(t,u-1,v)
            if (u .gt. 1) cp2(k) = cid(t,u-2,v)
         else
            cdir(k) = 2; cmul(k) = v-1; cp1(k) = cid(t,u,v-1)
            if (v .gt. 1) cp2(k) = cid(t,u,v-2)
         end if
      end do
      do L_ = 0, LMAXP + 2
         do lk = 0, LMAXA
            nh = nherm(L_); nk = nherm(lk)
            if (allocated(sumtab(L_,lk)%s)) deallocate(sumtab(L_,lk)%s)
            allocate(sumtab(L_,lk)%s(0:nh*nk-1))
            do h = 0, nh - 1
               do h2 = 0, nk - 1
                  o1 = h; o2 = h2
                  sumtab(L_,lk)%s(h*nk + h2) = cid(htu(0,o1)+htu(0,o2), htu(1,o1)+htu(1,o2), htu(2,o1)+htu(2,o2))
               end do
            end do
         end do
      end do
      lmaxa_used = 0
      nq = 0
      do k = 0, naux - 1
         nq(ax_l(k)) = nq(ax_l(k)) + ax_nprim(k)
         lmaxa_used = max(lmaxa_used, ax_l(k))
      end do
      gsize2 = 0
      do lx = 0, LMAXA
         nqp(lx) = (nq(lx) + NB - 1)/NB*NB
         gbase(lx) = gsize2
         gsize2 = gsize2 + int(nherm(lx),8)*nqp(lx)
         if (allocated(qt(lx)%ex)) deallocate(qt(lx)%ex, qt(lx)%cx, qt(lx)%cy, qt(lx)%cz, qt(lx)%shell, qt(lx)%prim, qt(lx)%atom)
         allocate(qt(lx)%ex(0:nqp(lx)), qt(lx)%cx(0:nqp(lx)), qt(lx)%cy(0:nqp(lx)), qt(lx)%cz(0:nqp(lx)), &
                  qt(lx)%shell(0:nqp(lx)), qt(lx)%prim(0:nqp(lx)), qt(lx)%atom(0:nqp(lx)))
         q = 0
         do k = 0, naux - 1
            if (ax_l(k) .ne. lx) cycle
            do g = 0, ax_nprim(k) - 1
               i = ax_first(k) + g
               qt(lx)%ex(q) = ax_exp(i); qt(lx)%cx(q) = ax_cen(1,i); qt(lx)%cy(q) = ax_cen(2,i); qt(lx)%cz(q) = ax_cen(3,i)
               qt(lx)%shell(q) = k; qt(lx)%prim(q) = g; qt(lx)%atom(q) = bas(1, norb+k+1)
               q = q + 1
            end do
         end do
         do while (q .lt. nqp(lx))
            qt(lx)%ex(q) = 1.0d0; qt(lx)%cx(q) = 1.0d3; qt(lx)%cy(q) = 1.0d3; qt(lx)%cz(q) = 1.0d3
            qt(lx)%shell(q) = -1; qt(lx)%prim(q) = 0; qt(lx)%atom(q) = -1
            q = q + 1
         end do
      end do
   end subroutine
end function

subroutine ops_init()
   integer :: x, y, c
   ops_b1(0) = op_t(0, [0,0], [0,0])
   do x = 0, 2
      ops_b1(1+x) = op_t(1, [0,0], [x,0])
      ops_b1(4+x) = op_t(1, [1,0], [x,0])
      ops_jx(x) = op_t(1, [0,0], [x,0])
      ops_jx(3+x) = op_t(1, [1,0], [x,0])
   end do
   c = 0
   do x = 0, 2
      do y = x, 2
         ops_h(c) = op_t(2, [0,0], [x,y]); c = c + 1
      end do
   end do
   do x = 0, 2
      do y = 0, 2
         ops_h(c) = op_t(2, [0,1], [x,y]); c = c + 1
      end do
   end do
   do x = 0, 2
      do y = x, 2
         ops_h(c) = op_t(2, [1,1], [x,y]); c = c + 1
      end do
   end do
end subroutine

integer(c_int) function mdj_aux_tables(l, nq_, nqp_, gbase_, ex, cx, cy, cz, sh) bind(C, name='mdj_aux_tables')
   integer(c_int), value :: l
   integer(c_int), intent(out) :: nq_, nqp_
   integer(c_long), intent(out) :: gbase_
   type(c_ptr), intent(out) :: ex, cx, cy, cz, sh
   mdj_aux_tables = -1
   if (naux .le. 0 .or. l .lt. 0 .or. l .gt. LMAXA) return
   nq_ = nq(l); nqp_ = nqp(l); gbase_ = gbase(l)
   ex = c_loc(qt(l)%ex(0)); cx = c_loc(qt(l)%cx(0)); cy = c_loc(qt(l)%cy(0)); cz = c_loc(qt(l)%cz(0))
   sh = c_loc(qt(l)%shell(0))
   mdj_aux_tables = lmaxa_used
end function

integer(c_long) function mdj_gsize() bind(C, name='mdj_gsize')
   mdj_gsize = gsize2
end function

end module mod_mdj_data
