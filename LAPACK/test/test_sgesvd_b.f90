! Scalar reverse: SGESVD_B — tall (m>n) and wide (m<n): sbar-only identity, then full VJP vs FD.
program test_sgesvd_b
  implicit none

  integer, parameter :: lda = 8, nmax = 8, ldu = 8, ldvt = 8, kmax = 5
  real, parameter :: h = 5.0e-3
  real, parameter :: fail_tol = 8.0e-2

  character, parameter :: jobu = 'S', jobvt = 'S'

  external :: sgesvd, sgesvd_b, sgemm
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer :: info, lwork, i, j, icase, m, n, k, iseed(4)
  real :: a(lda, nmax), adb(lda, nmax), ad(lda, nmax)
  real :: s(kmax), sbar(kmax), u(ldu, kmax), ubar(ldu, kmax), vt(ldvt, nmax), vtbar(ldvt, nmax)
  real :: a_p(lda, nmax), a_m(lda, nmax)
  real :: s_p(kmax), s_m(kmax), u_p(ldu, kmax), u_m(ldu, kmax), vt_p(ldvt, nmax), vt_m(ldvt, nmax)
  real, allocatable :: work(:)
  real :: rval(1), j_p, j_m, j_fd, vjp, err, ref, s_only_err, dref(kmax, kmax), tmpmk(ldu, kmax)

  allocate (work(1))

  do icase = 1, 2
    if (icase == 1) then
      m = 8
      n = 5
    else
      m = 5
      n = 8
    end if
    k = min(m, n)

    iseed = (/1096, MOD(1797+(77 + icase)*7, 4096), MOD(714+(77 + icase)*13, 4096), 2*MOD(204+(77 + icase)*19, 2048)+1/)
    a = 0.0
    do j = 1, n
      do i = 1, m
        call slarnv(1, iseed, 1, rval)
        a(i, j) = (rval(1) - 0.5) * 0.35
      end do
    end do
    do j = 1, min(m, n)
      a(j, j) = a(j, j) + 0.5 * real(j)
    end do

    call slarnv(1, iseed, k, sbar)
    sbar(1:k) = (sbar(1:k) - 0.5) * 0.1
    ubar = 0.0
    vtbar = 0.0

    call sgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, work, -1, info)
    lwork = int(work(1))
    deallocate (work)
    allocate (work(lwork))

    call sgesvd_b(jobu, jobvt, m, n, a, adb, lda, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, info)
    if (info == 2) then
      print *, 'SKIP icase: nearly equal singular values', icase
      stop 0
    end if
    if (info /= 0) then
      print *, 'FAIL: SGESVD_B (sbar-only) info = ', info, ' icase = ', icase
      stop 1
    end if

    dref = 0.0
    do i = 1, k
      dref(i, i) = sbar(i)
    end do
    call sgemm('N', 'N', m, k, k, 1.0, u, ldu, dref, kmax, 0.0, tmpmk, ldu)
    call sgemm('N', 'N', m, n, k, 1.0, tmpmk, ldu, vt, ldvt, 0.0, a_p, lda)
    s_only_err = 0.0
    do j = 1, n
      do i = 1, m
        s_only_err = max(s_only_err, abs(adb(i, j) - a_p(i, j)))
      end do
    end do
    print *, 'icase, Max err |ADB - U diag(SBAR) VT| (ubar=vtbar=0): ', icase, s_only_err
    if (s_only_err > 5.0e-5) then
      print *, 'FAIL: sbar-only pullback icase = ', icase
      stop 1
    end if

    call slarnv(1, iseed, k, sbar)
    sbar(1:k) = (sbar(1:k) - 0.5) * 0.1
    do j = 1, k
      call slarnv(1, iseed, 8, ubar(1, j))
    end do
    ubar(:, 1:k) = (ubar(:, 1:k) - 0.5) * 0.05
    do j = 1, n
      call slarnv(1, iseed, k, vtbar(1, j))
    end do
    vtbar(1:k, 1:n) = (vtbar(1:k, 1:n) - 0.5) * 0.05

    call sgesvd_b(jobu, jobvt, m, n, a, adb, lda, s, sbar, u, ubar, ldu, vt, vtbar, ldvt, work, lwork, info)
    if (info /= 0) then
      print *, 'FAIL: SGESVD_B full info = ', info, ' icase = ', icase
      stop 1
    end if

    do j = 1, n
      call slarnv(1, iseed, 8, ad(1, j))
    end do
    ad(:, :n) = (ad(:, :n) - 0.5) * 0.08
    ad(:, n + 1:) = 0.0
    ad(m + 1:, :) = 0.0
    vjp = 0.0
    do j = 1, n
      do i = 1, m
        vjp = vjp + adb(i, j) * ad(i, j)
      end do
    end do

    a_p = a
    do j = 1, n
      do i = 1, m
        a_p(i, j) = a(i, j) + h * ad(i, j)
      end do
    end do
    call sgesvd(jobu, jobvt, m, n, a_p, lda, s_p, u_p, ldu, vt_p, ldvt, work, lwork, info)
    if (info /= 0) stop 1
    j_p = contract_j(m, n, k, ldu, ldvt, u_p, s_p, vt_p, ubar, sbar, vtbar)

    a_m = a
    do j = 1, n
      do i = 1, m
        a_m(i, j) = a(i, j) - h * ad(i, j)
      end do
    end do
    call sgesvd(jobu, jobvt, m, n, a_m, lda, s_m, u_m, ldu, vt_m, ldvt, work, lwork, info)
    if (info /= 0) stop 1
    j_m = contract_j(m, n, k, ldu, ldvt, u_m, s_m, vt_m, ubar, sbar, vtbar)

    j_fd = (j_p - j_m) / (2.0 * h)
    err = abs(j_fd - vjp)
    ref = max(abs(vjp), abs(j_fd), 1.0e-6)
    print *, 'icase, VJP vs FD rel err: ', icase, err / ref
    if (err / ref > fail_tol) then
      print *, 'FAIL: reverse VJP icase = ', icase
      stop 1
    end if

    deallocate (work)
    allocate (work(1))
  end do

  deallocate (work)
  print *, 'PASS.'

contains

  real function contract_j(m0, n0, k0, ldu0, ldvt0, uu, ss, vvt, ub, sb, vtb)
    integer, intent(in) :: m0, n0, k0, ldu0, ldvt0
    real, intent(in) :: uu(ldu0, kmax), ss(kmax), vvt(ldvt0, nmax)
    real, intent(in) :: ub(ldu0, kmax), sb(kmax), vtb(ldvt0, nmax)
    integer :: ii, jj
    contract_j = 0.0
    do jj = 1, k0
      do ii = 1, m0
        contract_j = contract_j + ub(ii, jj) * uu(ii, jj)
      end do
    end do
    do jj = 1, k0
      contract_j = contract_j + sb(jj) * ss(jj)
    end do
    do jj = 1, n0
      do ii = 1, k0
        contract_j = contract_j + vtb(ii, jj) * vvt(ii, jj)
      end do
    end do
  end function contract_j

end program test_sgesvd_b
