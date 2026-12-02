! ZHPEVX_DV vector test: eigenvalue derivatives vs central FD (skip tight clusters).
program test_zhpevx_dv
  use test_precheck_common, only: make_well_separated_packed_zp
  implicit none
  external :: zhpevx, zhpevx_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n, ndir = 2, np = n*(n+1)/2
  double precision, parameter :: h = 1.0d-6, cluster_tol = 5.0d-4, tol_fd = 1.0d-3
  character :: jobz, range, uplo
  integer :: info, idir, i, j, k, iseed(4), m
  double precision :: vl, vu, abstol
  integer :: il, iu
  complex*16 :: ap(np), apd(np, ndir)
  double precision :: w(n), wd(ndir, n)
  complex*16 :: z(ldz, n), zd(ndir, ldz, n)
  complex*16 :: work(2*n), workd(ndir, 2*n)
  double precision :: rwork(7*n), rworkd(ndir, 7*n)
  integer :: iwork(5*n), ifail(n)
  complex*16 :: ap0(np), ap_plus(np), ap_minus(np)
  double precision :: w_ref(n), w_plus(n), w_minus(n)
  double precision :: r1(1), r2(1), gapl, gapr, mingap, rel_err, max_err
  complex*16 :: work_fd(2*n)
  double precision :: rwork_fd(7*n)
  integer :: n_ok

  jobz = 'V'
  range = 'A'
  uplo = 'L'
  vl = 0.0d0
  vu = 0.0d0
  il = 0
  iu = 0
  abstol = 0.0d0

  iseed = (/735, 1866, 2840, 1897/)

  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      call dlarnv(1, iseed, 1, r1)
      call dlarnv(1, iseed, 1, r2)
      ap0(k) = dcmplx(r1(1)*2.0d0 - 1.0d0, r2(1)*2.0d0 - 1.0d0)
      if (i == j) ap0(k) = dcmplx(dble(ap0(k)), 0.0d0)
    end do
  end do
  call make_well_separated_packed_zp(ap0, n, uplo)
  do idir = 1, ndir
    k = 0
    do j = 1, n
      do i = j, n
        k = k + 1
        call dlarnv(1, iseed, 1, r1)
        call dlarnv(1, iseed, 1, r2)
        apd(k, idir) = dcmplx(r1(1)*2.0d0 - 1.0d0, r2(1)*2.0d0 - 1.0d0) * 0.001d0
        if (i == j) apd(k, idir) = dcmplx(dble(apd(k, idir)), 0.0d0)
      end do
    end do
  end do

  ap = ap0
  call zhpevx(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w_ref, z, ldz, work, rwork, iwork, ifail, info)
  if (info /= 0) then
    write(*,*) 'FAIL: ZHPEVX reference info =', info
    stop 1
  end if

  ap = ap0
  call zhpevx_dv(jobz, range, uplo, n, ap, apd, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, &
                 rwork, rworkd, iwork, ifail, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: ZHPEVX_DV info =', info
    stop 1
  end if

  max_err = 0.0d0
  n_ok = 0
  do idir = 1, ndir
    do i = 1, n
      if (i == 1) then
        gapl = 1.0d30
      else
        gapl = abs(w_ref(i) - w_ref(i-1))
      end if
      if (i == n) then
        gapr = 1.0d30
      else
        gapr = abs(w_ref(i+1) - w_ref(i))
      end if
      mingap = min(gapl, gapr)
      if (mingap <= cluster_tol * (1.0d0 + abs(w_ref(i)))) cycle

      ap_plus = ap0 + h * apd(:, idir)
      ap_minus = ap0 - h * apd(:, idir)
      call zhpevx(jobz, range, uplo, n, ap_plus, vl, vu, il, iu, abstol, m, w_plus, z, ldz, work_fd, rwork_fd, iwork, ifail, info)
      if (info /= 0) cycle
      call zhpevx(jobz, range, uplo, n, ap_minus, vl, vu, il, iu, abstol, m, w_minus, z, ldz, work_fd, rwork_fd, iwork, ifail, info)
      if (info /= 0) cycle

      rel_err = abs((w_plus(i) - w_minus(i)) / (2.0d0 * h) - wd(idir, i)) / &
          max(1.0d0, abs((w_plus(i)-w_minus(i))/(2.0d0*h)), abs(wd(idir, i)))
      max_err = max(max_err, rel_err)
      n_ok = n_ok + 1
      if (rel_err > tol_fd) then
        write(*,*) 'FAIL: ZHPEVX_DV FD check idir=', idir, ' i=', i, ' rel_err=', rel_err
        stop 1
      end if
    end do
  end do

  if (n_ok == 0) then
    write(*,*) 'FAIL: No eigenvalue derivatives validated'
    stop 1
  end if
  write(*,*) 'PASS: ZHPEVX_DV eigenvalue derivatives agree with FD (max rel err', max_err, ')'
end program test_zhpevx_dv
