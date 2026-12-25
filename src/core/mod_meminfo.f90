! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! mod_meminfo: reports currently-available system memory, used by

module mod_meminfo
implicit none
private
public :: get_available_memory_bytes
public :: get_memory_budget_bytes
public :: get_store_threshold_bytes
public :: engine_mem_cap_bytes
public :: get_process_memory_bytes
public :: mem_mark, mem_window, mem_inv_add, mem_inv_report
public :: stage_enter
public :: engine_avail_at_start_bytes
public :: release_free_memory

integer(8),parameter :: FALLBACK_BYTES = 8_8*1024_8*1024_8*1024_8

integer(8) :: engine_mem_cap_bytes = 0_8
integer(8) :: hwm_floor = 0_8

integer(8) :: engine_avail_at_start_bytes = 0_8

integer,parameter :: MEM_INV_MAX = 256
character(len=40),save :: mem_inv_name(MEM_INV_MAX) = ''
integer(8),save :: mem_inv_bytes(MEM_INV_MAX) = 0_8
integer,save :: mem_inv_n = 0

contains

integer(8) function get_available_memory_bytes() result(bytes)
    implicit none
    integer :: unit,ios
    character(256) :: line
    integer(8) :: kb
    logical :: found

    bytes = FALLBACK_BYTES
    found = .false.

    open(newunit=unit,file="/proc/meminfo",status="old",action="read",iostat=ios)
    if (ios /= 0) return

    do
       read(unit,"(A)",iostat=ios) line
       if (ios /= 0) exit
       if (index(line,"MemAvailable:") == 1) then
          read(line(14:),*,iostat=ios) kb
          if (ios == 0) then
             bytes = kb * 1024_8
             found = .true.
          endif
          exit
       endif
    enddo
    close(unit)

    if (.not. found) bytes = FALLBACK_BYTES

end function get_available_memory_bytes

integer(8) function get_memory_budget_bytes() result(bytes)
    implicit none
    integer(8) :: available_now
    available_now = get_available_memory_bytes()
    if (engine_mem_cap_bytes .gt. 0_8) then
       bytes = min(engine_mem_cap_bytes, available_now)
    else
       bytes = available_now
    endif
end function get_memory_budget_bytes

subroutine get_process_memory_bytes(rss_bytes, hwm_bytes)
    implicit none
    integer(8),intent(out) :: rss_bytes, hwm_bytes
    integer :: unit, ios
    character(256) :: line
    integer(8) :: val_kb
    rss_bytes = 0_8
    hwm_bytes = 0_8
    open(newunit=unit,file="/proc/self/status",status="old",action="read",iostat=ios)
    if (ios /= 0) return
    do
       read(unit,"(A)",iostat=ios) line
       if (ios /= 0) exit
       if (index(line,"VmRSS:") == 1) then
          read(line(7:),*,iostat=ios) val_kb
          if (ios == 0) rss_bytes = val_kb * 1024_8
       else if (index(line,"VmHWM:") == 1) then
          read(line(7:),*,iostat=ios) val_kb
          if (ios == 0) hwm_bytes = val_kb * 1024_8
       endif
    enddo
    close(unit)
    hwm_bytes = max(hwm_bytes, hwm_floor)
end subroutine get_process_memory_bytes

integer(8) function get_store_threshold_bytes() result(bytes)
    implicit none
    integer(8) :: budget, reserve
    real(8),parameter :: safety_fraction = 0.5d0, reserve_fraction = 0.1d0
    integer(8),parameter :: reserve_cap_bytes = 4_8*1024_8*1024_8*1024_8
    budget = get_memory_budget_bytes()
    reserve = min(reserve_cap_bytes, int(budget*reserve_fraction, 8))
    bytes = max(0_8, int(budget*safety_fraction, 8) - reserve)
end function get_store_threshold_bytes

subroutine release_free_memory()
use iso_c_binding
use omp_lib, only: omp_get_max_threads
implicit none
interface
   function c_malloc(sz) bind(C, name="malloc") result(p)
   import :: c_size_t, c_ptr
   integer(c_size_t),value :: sz
   type(c_ptr) :: p
   end function c_malloc
   subroutine c_free(p) bind(C, name="free")
   import :: c_ptr
   type(c_ptr),value :: p
   end subroutine c_free
   function c_madvise(addr, len, advice) bind(C, name="madvise") result(r)
   import :: c_intptr_t, c_size_t, c_int
   integer(c_intptr_t),value :: addr
   integer(c_size_t),value :: len
   integer(c_int),value :: advice
   integer(c_int) :: r
   end function c_madvise
   function c_malloc_trim(pad) bind(C, name="malloc_trim") result(r)
   import :: c_size_t, c_int
   integer(c_size_t),value :: pad
   integer(c_int) :: r
   end function c_malloc_trim
end interface
integer,parameter :: NBLK = 16
integer(c_size_t),parameter :: BLK = 4_c_size_t*1024_c_size_t*1024_c_size_t
integer(c_int),parameter :: MADV_DONTNEED = 4
integer(c_intptr_t),parameter :: PG = 4096
type(c_ptr) :: pb(NBLK)
integer(c_intptr_t) :: a0, a1
integer(c_int) :: r
integer :: k
!$omp parallel private(pb, a0, a1, r, k) num_threads(omp_get_max_threads())
pb = c_null_ptr
do k = 1,NBLK
   pb(k) = c_malloc(BLK)
   if (.not. c_associated(pb(k))) exit
   a0 = transfer(pb(k), a0)
   a1 = ((a0 + int(BLK,c_intptr_t)) / PG) * PG
   a0 = ((a0 + PG - 1) / PG) * PG + PG
   if (a1 .gt. a0) r = c_madvise(a0, int(a1-a0,c_size_t), MADV_DONTNEED)
enddo
do k = NBLK,1,-1
   if (c_associated(pb(k))) call c_free(pb(k))
enddo
!$omp end parallel
r = c_malloc_trim(0_c_size_t)
end subroutine release_free_memory

subroutine mem_mark(label, verbose)
    implicit none
    character(len=*),intent(in) :: label
    integer,intent(in) :: verbose
    integer(8) :: rss, hwm
    character(len=40) :: gtxt
    if (verbose .lt. 2) return
    call get_process_memory_bytes(rss, hwm)
    gtxt = ''
    print '(A,A,A,F7.2,A,F7.2,A,A)', " [mem] ", label, ": RSS ", real(rss,8)/1024.0d0**3, " GB, peak ", &
          real(hwm,8)/1024.0d0**3, " GB", trim(gtxt)
    call flush(6)
end subroutine mem_mark

subroutine stage_enter(label)
    implicit none
    character(len=*),intent(in) :: label
    integer(8),save :: c0 = -1
    integer(8) :: c1, cr
    call system_clock(c1, cr)
    if (c0 .lt. 0) c0 = c1
    print '(A,A,A,F10.2,A)', " [stage] ", label, "   wall ", real(c1-c0,8)/real(cr,8), " s"
    call flush(6)
end subroutine stage_enter

subroutine mem_window(label, verbose)
    implicit none
    character(len=*),intent(in) :: label
    integer,intent(in) :: verbose
    integer(8) :: rss, hwm
    integer :: u, ios
    if (verbose .lt. 2) return
    call get_process_memory_bytes(rss, hwm)
    hwm_floor = hwm
    call raw_hwm(hwm)
    print '(A,A,A,F7.2,A,F7.2,A)', " [mem] ", label, ": RSS ", real(rss,8)/1024.0d0**3, " GB, peak since the last mark ", &
          real(hwm,8)/1024.0d0**3, " GB"
    call flush(6)
    open(newunit=u, file="/proc/self/clear_refs", status="old", action="write", iostat=ios)
    if (ios .eq. 0) then
       write(u,'(A)',iostat=ios) "5"
       close(u)
    endif
contains
    subroutine raw_hwm(h)
    integer(8),intent(out) :: h
    integer :: un, io
    character(256) :: line
    integer(8) :: kb
    h = 0_8
    open(newunit=un,file="/proc/self/status",status="old",action="read",iostat=io)
    if (io /= 0) return
    do
       read(un,"(A)",iostat=io) line
       if (io /= 0) exit
       if (index(line,"VmHWM:") == 1) then
          read(line(7:),*,iostat=io) kb
          if (io == 0) h = kb * 1024_8
       endif
    enddo
    close(un)
    end subroutine raw_hwm
end subroutine mem_window

subroutine mem_inv_add(name, bytes)
    implicit none
    character(len=*),intent(in) :: name
    integer(8),intent(in) :: bytes
    if (mem_inv_n .ge. MEM_INV_MAX) return
    mem_inv_n = mem_inv_n + 1
    mem_inv_name(mem_inv_n) = name
    mem_inv_bytes(mem_inv_n) = bytes
end subroutine mem_inv_add

subroutine mem_inv_report()
    implicit none
    integer :: i, j, jmax
    integer(8) :: tot
    logical :: done(MEM_INV_MAX)
    done = .false.
    tot = 0_8
    do i = 1,mem_inv_n
       tot = tot + mem_inv_bytes(i)
    enddo
    do i = 1,mem_inv_n
       jmax = 0
       do j = 1,mem_inv_n
          if (.not. done(j)) then
             if (jmax .eq. 0) then
                jmax = j
             else if (mem_inv_bytes(j) .gt. mem_inv_bytes(jmax)) then
                jmax = j
             endif
          endif
       enddo
       if (jmax .eq. 0) exit
       done(jmax) = .true.
       if (mem_inv_bytes(jmax) .ge. 20000000_8) &
          print '(A,A,F8.3,A)', " [mem]   ", mem_inv_name(jmax), real(mem_inv_bytes(jmax),8)/1024.0d0**3, " GB"
    enddo
    print '(A,F8.3,A)', " [mem]   total of the list: ", real(tot,8)/1024.0d0**3, " GB"
    call flush(6)
    mem_inv_n = 0
end subroutine mem_inv_report

end module mod_meminfo
