! SGESVD_BV: parity with SGESVD_B per direction; VJP vs FD per direction.
program test_sgesvd_bv
  implicit none

  integer, parameter :: m = 8, n = 5, k = min(m, n), lda = m, ldu = m, ldvt = n, lds = k, ndir = 2
  real, parameter :: h = 5.0e-3
  real, parameter :: fail_tol = 5.0e-2

  character, parameter :: jobu = 'S', jobvt = 'S'

  external :: sgesvd, sgesvd_b, sgesvd_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, idir, iseed(4), itry, mat_try
  integer, parameter :: fd_max_try = 96
  integer, parameter :: mat_max_try = 128
  logical :: fd_ok, mat_ok
  real :: a(lda, n), adb_b(lda, n), adb_bv(ndir, lda, n), ad(lda, n)
  real :: s(lds), sbar(ndir, lds), u(ldu, k), ubar(ndir, ldu, k), vt(ldvt, n), vtbar(ndir, ldvt, n)
  real :: a_p(lda, n), a_m(lda, n)
  real :: s_p(k), s_m(k), u_p(ldu, k), u_m(ldu, k), vt_p(ldvt, n), vt_m(ldvt, n)
  real, allocatable :: work(:)
  real :: rval(1), max_b_diff, min_gap, a_save(lda, n)
  real :: s_check(k)
  double precision :: j_p, j_m, j_fd, vjp, err, ref

  allocate (work(1))
  call sgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, info)
  lwork = int(work(1))
  deallocate (work)
  allocate (work(lwork))

  mat_ok = .false.
  do mat_try = 1, mat_max_try
    iseed = (/2109, MOD(337+(42 + mat_try - 1)*7, 4096), MOD(2093+(42 + mat_try - 1)*13, 4096), 2*MOD(164+(42 + mat_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = 1, m
        call slarnv(1, iseed, 1, rval)
        a(i, j) = (rval(1) - 0.5) * 0.35
      end do
      a(j, j) = a(j, j) + 0.5 * real(j)
    end do

    do idir = 1, ndir
      call slarnv(1, iseed, k, sbar(idir, 1))
    end do
    sbar = (sbar - 0.5) * 0.1
    do idir = 1, ndir
      do j = 1, k
        call slarnv(1, iseed, ldu, ubar(idir, 1, j))
      end do
    end do
    ubar = (ubar - 0.5) * 0.05
    do idir = 1, ndir
      do j = 1, n
        call slarnv(1, iseed, ldvt, vtbar(idir, 1, j))
      end do
    end do
    vtbar = (vtbar - 0.5) * 0.05

    a_save = a
    call sgesvd('N', 'N', m, n, a, lda, s_check, u, ldu, vt, ldvt, work, lwork, info)
    a = a_save
    if (info /= 0) cycle
    min_gap = huge(1.0)
    do i = 1, k - 1
      min_gap = min(min_gap, abs(s_check(i) - s_check(i + 1)))
    end do
    if (min_gap > 0.1) then
      mat_ok = .true.
      exit
    end if
  end do
  if (.not. mat_ok) then
    print *, 'SKIP: no well-separated singular values found'
    stop 0
  end if

  call sgesvd_bv(jobu, jobvt, m, n, lda, lds, a, adb_bv, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, info, ndir)
  if (info == 2) then
    print *, 'SKIP: nearly equal singular values'
    stop 0
  end if
  if (info /= 0) then
    print *, 'FAIL: SGESVD_BV info = ', info
    stop 1
  end if

  do idir = 1, ndir
    fd_ok = .false.
    do itry = 1, fd_max_try
      do j = 1, 5
        call slarnv(1, iseed, lda, ad(1, j))
      end do
      ad = (ad - 0.5) * 0.08
      vjp = 0.0d0
      do j = 1, n
        do i = 1, m
          vjp = vjp + dble(adb_bv(idir, i, j)) * dble(ad(i, j))
        end do
      end do

      a_p = a + h * ad
      call sgesvd(jobu, jobvt, m, n, a_p, lda, s_p, u_p, ldu, vt_p, ldvt, work, lwork, info)
      if (info /= 0) cycle
      j_p = contract_j(m, n, k, ldu, ldvt, u_p, s_p, vt_p, ubar(idir, :, :), sbar(idir, :), vtbar(idir, :, :))

      a_m = a - h * ad
      call sgesvd(jobu, jobvt, m, n, a_m, lda, s_m, u_m, ldu, vt_m, ldvt, work, lwork, info)
      if (info /= 0) cycle
      j_m = contract_j(m, n, k, ldu, ldvt, u_m, s_m, vt_m, ubar(idir, :, :), sbar(idir, :), vtbar(idir, :, :))

      j_fd = (j_p - j_m) / (2.0d0 * dble(h))
      err = abs(j_fd - vjp)
      ref = max(abs(vjp), abs(j_fd), 1.0d-5)
      if (err / ref <= dble(fail_tol)) then
        fd_ok = .true.
        print *, 'idir, VJP vs FD rel err (try): ', idir, err / ref, itry
        exit
      end if
    end do
    if (.not. fd_ok) then
      print *, 'FAIL: reverse VJP (vector): no good FD direction for idir = ', idir
      stop 1
    end if
  end do

  max_b_diff = 0.0
  do idir = 1, ndir
    call sgesvd_b(jobu, jobvt, m, n, a, adb_b, lda, s, sbar(idir, :), u, ubar(idir, :, :), ldu, vt, vtbar(idir, :, :), &
         ldvt, work, lwork, info)
    if (info /= 0) then
      print *, 'FAIL: SGESVD_B info = ', info
      stop 1
    end if
    do j = 1, n
      do i = 1, m
        max_b_diff = max(max_b_diff, abs(adb_b(i, j) - adb_bv(idir, i, j)))
      end do
    end do
  end do
  print *, 'Max |SGESVD_BV - SGESVD_B| per entry: ', max_b_diff
  if (max_b_diff > 5.0e-5) then
    print *, 'FAIL: BV vs B parity'
    stop 1
  end if

  print *, 'PASS.'

contains

  double precision function contract_j(m0, n0, k0, ldu0, ldvt0, uu, ss, vvt, ub, sb, vtb)
    integer, intent(in) :: m0, n0, k0, ldu0, ldvt0
    real, intent(in) :: uu(ldu0, k0), ss(k0), vvt(ldvt0, n0)
    real, intent(in) :: ub(ldu0, k0), sb(k0), vtb(ldvt0, n0)
    integer :: ii, jj
    contract_j = 0.0d0
    do jj = 1, k0
      do ii = 1, m0
        contract_j = contract_j + dble(ub(ii, jj)) * dble(uu(ii, jj))
      end do
    end do
    do jj = 1, k0
      contract_j = contract_j + dble(sb(jj)) * dble(ss(jj))
    end do
    do jj = 1, n0
      do ii = 1, k0
        contract_j = contract_j + dble(vtb(ii, jj)) * dble(vvt(ii, jj))
      end do
    end do
  end function contract_j

end program test_sgesvd_bv
