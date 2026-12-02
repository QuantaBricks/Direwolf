! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! Pair kernels of the VV10 Hessian (mod_vv10_hess): plain array routines,

module mod_vv10_pair
implicit none
private
public :: v10_block_sums, v10_block_sums4, v10_block_k2, v10_block_k3, v10_sel

contains

subroutine v10_block_sums(ni, xi, oi, ki, qi, nj, xj, oj, kj, qj, ac, ge, rr)
integer,intent(in) :: ni, nj
real(8),intent(in) :: xi(3,ni), oi(ni), ki(ni), qi(ni), xj(nj,3), oj(nj), kj(nj), qj(nj)
real(8),intent(inout) :: ac(ni,6), ge(ni,3,3), rr(6)
integer :: i, j
real(8) :: dx, dy, dz, s, g, h, ig, ih, id, p, pg, ph, pgg, phh, pgh, ps, pgs, pwgs, pss, q, o, k
real(8) :: a1,a2,a3,a4,a5,a6,e11,e21,e31,e12,e22,e32,e13,e23,e33,r1,r2,r3,r4,r5,r6,u,v
do i = 1,ni
   o = oi(i) ; k = ki(i)
   a1=0;a2=0;a3=0;a4=0;a5=0;a6=0
   e11=0;e21=0;e31=0;e12=0;e22=0;e32=0;e13=0;e23=0;e33=0
   r1=0;r2=0;r3=0;r4=0;r5=0;r6=0
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,pg,ph,pgg,phh,pgh,ps,pgs,pwgs,pss,q,u,v) &
   !$omp& reduction(+:a1,a2,a3,a4,a5,a6,e11,e21,e31,e12,e22,e32,e13,e23,e33,r1,r2,r3,r4,r5,r6)
   do j = 1,nj
      dx = xi(1,i) - xj(j,1) ; dy = xi(2,i) - xj(j,2) ; dz = xi(3,i) - xj(j,3)
      s = dx*dx + dy*dy + dz*dz
      g = o*s + k ; h = oj(j)*s + kj(j)
      id = g + h
      p = 1.0d0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5d0*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v
      pgg = p*(u*u + ig*ig + id*id)
      phh = p*(v*v + ih*ih + id*id)
      pgh = p*(u*v + id*id)
      ps  = o*pg + oj(j)*ph
      pgs = o*pgg + oj(j)*pgh
      pwgs = pg + s*pgs
      pss = o*o*pgg + 2.0d0*o*oj(j)*pgh + oj(j)*oj(j)*phh
      q = qj(j)
      a1 = a1 + q*p ; a2 = a2 + q*pg ; a3 = a3 + q*s*pg
      a4 = a4 + q*pgg ; a5 = a5 + q*s*pgg ; a6 = a6 + q*s*s*pgg
      u = 2.0d0*q
      e11 = e11 + u*ps*dx ; e21 = e21 + u*ps*dy ; e31 = e31 + u*ps*dz
      e12 = e12 + u*pgs*dx ; e22 = e22 + u*pgs*dy ; e32 = e32 + u*pgs*dz
      e13 = e13 + u*pwgs*dx ; e23 = e23 + u*pwgs*dy ; e33 = e33 + u*pwgs*dz
      v = 4.0d0*q*pss ; u = u*ps
      r1 = r1 + v*dx*dx + u ; r2 = r2 + v*dx*dy ; r3 = r3 + v*dx*dz
      r4 = r4 + v*dy*dy + u ; r5 = r5 + v*dy*dz ; r6 = r6 + v*dz*dz + u
   enddo
   ac(i,1)=ac(i,1)+a1 ; ac(i,2)=ac(i,2)+a2 ; ac(i,3)=ac(i,3)+a3
   ac(i,4)=ac(i,4)+a4 ; ac(i,5)=ac(i,5)+a5 ; ac(i,6)=ac(i,6)+a6
   ge(i,1,1)=ge(i,1,1)+e11 ; ge(i,2,1)=ge(i,2,1)+e21 ; ge(i,3,1)=ge(i,3,1)+e31
   ge(i,1,2)=ge(i,1,2)+e12 ; ge(i,2,2)=ge(i,2,2)+e22 ; ge(i,3,2)=ge(i,3,2)+e32
   ge(i,1,3)=ge(i,1,3)+e13 ; ge(i,2,3)=ge(i,2,3)+e23 ; ge(i,3,3)=ge(i,3,3)+e33
   rr(1)=rr(1)+qi(i)*r1 ; rr(2)=rr(2)+qi(i)*r2 ; rr(3)=rr(3)+qi(i)*r3
   rr(4)=rr(4)+qi(i)*r4 ; rr(5)=rr(5)+qi(i)*r5 ; rr(6)=rr(6)+qi(i)*r6
enddo
end subroutine v10_block_sums

subroutine v10_block_sums4(ni, xi, oi, ki, qi, nj, xj, oj, kj, qj, ac, ge, rr)
integer,intent(in) :: ni, nj
real(4),intent(in) :: xi(ni,3), oi(ni), ki(ni), xj(nj,3), oj(nj), kj(nj), qj(nj)
real(8),intent(in) :: qi(ni)
real(8),intent(inout) :: ac(ni,6), ge(ni,3,3), rr(6)
integer :: i, j
real(4) :: dx, dy, dz, s, g, h, ig, ih, id, p, pg, ph, pgg, phh, pgh, ps, pgs, pwgs, pss, q, o, k
real(4) :: a1,a2,a3,a4,a5,a6,e11,e21,e31,e12,e22,e32,e13,e23,e33,r1,r2,r3,r4,r5,r6,u,v
do i = 1,ni
   o = oi(i) ; k = ki(i)
   a1=0;a2=0;a3=0;a4=0;a5=0;a6=0
   e11=0;e21=0;e31=0;e12=0;e22=0;e32=0;e13=0;e23=0;e33=0
   r1=0;r2=0;r3=0;r4=0;r5=0;r6=0
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,pg,ph,pgg,phh,pgh,ps,pgs,pwgs,pss,q,u,v) &
   !$omp& reduction(+:a1,a2,a3,a4,a5,a6,e11,e21,e31,e12,e22,e32,e13,e23,e33,r1,r2,r3,r4,r5,r6)
   do j = 1,nj
      dx = xi(i,1) - xj(j,1) ; dy = xi(i,2) - xj(j,2) ; dz = xi(i,3) - xj(j,3)
      s = dx*dx + dy*dy + dz*dz
      g = o*s + k ; h = oj(j)*s + kj(j)
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v
      pgg = p*(u*u + ig*ig + id*id)
      phh = p*(v*v + ih*ih + id*id)
      pgh = p*(u*v + id*id)
      ps  = o*pg + oj(j)*ph
      pgs = o*pgg + oj(j)*pgh
      pwgs = pg + s*pgs
      pss = o*o*pgg + 2.0*o*oj(j)*pgh + oj(j)*oj(j)*phh
      q = qj(j)
      a1 = a1 + q*p ; a2 = a2 + q*pg ; a3 = a3 + q*s*pg
      a4 = a4 + q*pgg ; a5 = a5 + q*s*pgg ; a6 = a6 + q*s*s*pgg
      u = 2.0*q
      e11 = e11 + u*ps*dx ; e21 = e21 + u*ps*dy ; e31 = e31 + u*ps*dz
      e12 = e12 + u*pgs*dx ; e22 = e22 + u*pgs*dy ; e32 = e32 + u*pgs*dz
      e13 = e13 + u*pwgs*dx ; e23 = e23 + u*pwgs*dy ; e33 = e33 + u*pwgs*dz
      v = 4.0*q*pss ; u = u*ps
      r1 = r1 + v*dx*dx + u ; r2 = r2 + v*dx*dy ; r3 = r3 + v*dx*dz
      r4 = r4 + v*dy*dy + u ; r5 = r5 + v*dy*dz ; r6 = r6 + v*dz*dz + u
   enddo
   ac(i,1)=ac(i,1)+a1 ; ac(i,2)=ac(i,2)+a2 ; ac(i,3)=ac(i,3)+a3
   ac(i,4)=ac(i,4)+a4 ; ac(i,5)=ac(i,5)+a5 ; ac(i,6)=ac(i,6)+a6
   ge(i,1,1)=ge(i,1,1)+e11 ; ge(i,2,1)=ge(i,2,1)+e21 ; ge(i,3,1)=ge(i,3,1)+e31
   ge(i,1,2)=ge(i,1,2)+e12 ; ge(i,2,2)=ge(i,2,2)+e22 ; ge(i,3,2)=ge(i,3,2)+e32
   ge(i,1,3)=ge(i,1,3)+e13 ; ge(i,2,3)=ge(i,2,3)+e23 ; ge(i,3,3)=ge(i,3,3)+e33
   rr(1)=rr(1)+qi(i)*dble(r1) ; rr(2)=rr(2)+qi(i)*r2 ; rr(3)=rr(3)+qi(i)*r3
   rr(4)=rr(4)+qi(i)*r4 ; rr(5)=rr(5)+qi(i)*r5 ; rr(6)=rr(6)+qi(i)*r6
enddo
end subroutine v10_block_sums4

subroutine v10_block_k2(ni, x1, x2, x3, oi, ki, nj, y1, y2, y3, oj, kj, ld, K)
integer,intent(in) :: ni, nj, ld
real(4),intent(in) :: x1(ni), x2(ni), x3(ni), oi(ni), ki(ni), y1(nj), y2(nj), y3(nj), oj(nj), kj(nj)
real(4),intent(out) :: K(ld,*)
integer :: i, j
real(4) :: dx, dy, dz, s, g, h, ig, ih, id, p, u, v, pg, ph, pgh, a, b, z1, z2, z3, oo, kk
real(4),parameter :: c6 = 1.0/6.0
do j = 1,nj
   z1 = y1(j) ; z2 = y2(j) ; z3 = y3(j) ; oo = oj(j) ; kk = kj(j) ; b = c6*kk
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh,a)
   do i = 1,ni
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      a = c6*ki(i)
      K(i,j)       = p + b*ph + a*(pg + b*pgh)
      K(ni+i,j)    = s*(pg + b*pgh)
      K(i,nj+j)    = s*(ph + a*pgh)
      K(ni+i,nj+j) = s*s*pgh
   enddo
enddo
end subroutine v10_block_k2

subroutine v10_block_k3(ni, x1, x2, x3, oi, ki, nj, y1, y2, y3, oj, kj, ld, K)
integer,intent(in) :: ni, nj, ld
real(4),intent(in) :: x1(ni), x2(ni), x3(ni), oi(ni), ki(ni), y1(nj), y2(nj), y3(nj), oj(nj), kj(nj)
real(4),intent(out) :: K(ld,*)
integer :: i, j
real(4) :: dx, dy, dz, s, g, h, ig, ih, id, p, u, v, pg, ph, pgh, z1, z2, z3, oo, kk
do j = 1,nj
   z1 = y1(j) ; z2 = y2(j) ; z3 = y3(j) ; oo = oj(j) ; kk = kj(j)
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh)
   do i = 1,ni
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      K(i,j) = p          ; K(i,nj+j) = ph          ; K(i,2*nj+j) = s*ph
      K(ni+i,j) = pg      ; K(ni+i,nj+j) = pgh      ; K(ni+i,2*nj+j) = s*pgh
      K(2*ni+i,j) = s*pg  ; K(2*ni+i,nj+j) = s*pgh  ; K(2*ni+i,2*nj+j) = s*s*pgh
   enddo
enddo
end subroutine v10_block_k3

subroutine v10_sel(nch, ri, si, xi, oi, ki, rj, sj, xj, oj, kj, K, ld)
integer,intent(in) :: nch, ri, rj, ld, si(nch+1), sj(nch+1)
real(4),intent(in) :: xi(ri,3), oi(ri), ki(ri), xj(rj,3), oj(rj), kj(rj)
real(4),intent(out) :: K(ld,rj)
integer :: j, ci, cj, i0, i1
do cj = 1,nch
   do j = sj(cj)+1, sj(cj+1)
      do ci = 1,nch
         i0 = si(ci)+1 ; i1 = si(ci+1)
         if (i1 .lt. i0) cycle
         call v10_col(10*(nch*10+ci)+cj, i1-i0+1, xi(i0,1), xi(i0,2), xi(i0,3), oi(i0), ki(i0), &
                      xj(j,1), xj(j,2), xj(j,3), oj(j), kj(j), K(i0,j))
      enddo
   enddo
enddo
end subroutine v10_sel

subroutine v10_col(kind, n, x1, x2, x3, oi, ki, z1, z2, z3, oo, kk, K)
integer,intent(in) :: kind, n
real(4),intent(in) :: x1(n), x2(n), x3(n), oi(n), ki(n), z1, z2, z3, oo, kk
real(4),intent(out) :: K(n)
integer :: i
real(4) :: dx, dy, dz, s, g, h, ig, ih, id, p, u, v, pg, ph, pgh, a, b
real(4),parameter :: c6 = 1.0/6.0
b = c6*kk
select case (kind)
case (211)
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh,a)
   do i = 1,n
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      a = c6*ki(i)
      K(i) = p + b*ph + a*(pg + b*pgh)
   enddo
case (212)
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh,a)
   do i = 1,n
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      a = c6*ki(i)
      K(i) = s*(ph + a*pgh)
   enddo
case (221)
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh,a)
   do i = 1,n
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      a = c6*ki(i)
      K(i) = s*(pg + b*pgh)
   enddo
case (222)
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh,a)
   do i = 1,n
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      a = c6*ki(i)
      K(i) = s*s*pgh
   enddo
case (311)
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh,a)
   do i = 1,n
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      a = c6*ki(i)
      K(i) = p
   enddo
case (312)
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh,a)
   do i = 1,n
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      a = c6*ki(i)
      K(i) = ph
   enddo
case (313)
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh,a)
   do i = 1,n
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      a = c6*ki(i)
      K(i) = s*ph
   enddo
case (321)
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh,a)
   do i = 1,n
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      a = c6*ki(i)
      K(i) = pg
   enddo
case (322)
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh,a)
   do i = 1,n
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      a = c6*ki(i)
      K(i) = pgh
   enddo
case (323)
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh,a)
   do i = 1,n
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      a = c6*ki(i)
      K(i) = s*pgh
   enddo
case (331)
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh,a)
   do i = 1,n
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      a = c6*ki(i)
      K(i) = s*pg
   enddo
case (332)
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh,a)
   do i = 1,n
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      a = c6*ki(i)
      K(i) = s*pgh
   enddo
case (333)
   !$omp simd private(dx,dy,dz,s,g,h,ig,ih,id,p,u,v,pg,ph,pgh,a)
   do i = 1,n
      dx = x1(i) - z1 ; dy = x2(i) - z2 ; dz = x3(i) - z3
      s = dx*dx + dy*dy + dz*dz
      g = oi(i)*s + ki(i) ; h = oo*s + kk
      id = g + h
      p = 1.0/(g*h*id)
      ig = p*h*id ; ih = p*g*id ; id = p*g*h
      p = -1.5*p
      u = ig + id ; v = ih + id
      pg = -p*u ; ph = -p*v ; pgh = p*(u*v + id*id)
      a = c6*ki(i)
      K(i) = s*s*pgh
   enddo
end select
end subroutine v10_col

end module mod_vv10_pair
