! ZHPEVD_DV vector test: eigenvalue derivatives vs central FD (skip tight clusters).
program test_zhpevd_dv
  use test_precheck_common, only: make_well_separated_packed_zp
  implicit none
  external :: zhpevd, zhpevd_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n, ndir = 2, np = n*(n+1)/2
  double precision, parameter :: h = 1.0d-6, cluster_tol = 5.0d-4, tol_fd = 1.0d-3
  character :: jobz, uplo
  integer :: info, idir, i, j, k, iseed(4), lwork, lrwork, liwork
  complex*16 :: ap(np), apd(np, ndir)
  double precision :: w(n), wd(ndir, n)
  complex*16 :: z(ldz, n)
  complex*16 :: zd(ndir, ldz, n)
  complex*16, allocatable :: work(:), workd(:,:)
  double precision, allocatable :: rwork(:), rworkd(:,:)
  integer, allocatable :: iwork(:)
  complex*16 :: ap0(np), ap_plus(np), ap_minus(np)
  double precision :: w_ref(n), w_plus(n), w_minus(n)
  double precision :: r1(1), r2(1), gapl, gapr, mingap, rel_err, max_err
  complex*16, allocatable :: work_fd(:)
  double precision, allocatable :: rwork_fd(:)
  integer :: n_ok

  jobz = 'V'
  uplo = 'L'

  iseed = (/2772, 2956, 559, 2613/)

  k = 0
  do j = 1, n
    do i = j, n
      k = k + 1
      call dlarnv(1, iseed, 1, r1)
      call dlarnv(1, iseed, 1, r2)
      ap(k) = dcmplx(r1(1)*2.0d0 - 1.0d0, r2(1)*2.0d0 - 1.0d0)
      if (i == j) ap(k) = dcmplx(dble(ap(k)), 0.0d0)
    end do
  end do
  call make_well_separated_packed_zp(ap, n, uplo)
  ap0 = ap

  lwork = -1
  lrwork = -1
  liwork = -1
  allocate(work(1), rwork(1), iwork(1))
  call zhpevd(jobz, uplo, n, ap, w, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
  lwork = max(1, int(dble(work(1))))
  lrwork = max(1, int(rwork(1)))
  liwork = max(1, iwork(1))
  deallocate(work, rwork, iwork)
  allocate(work(lwork), workd(ndir, lwork), rwork(lrwork), rworkd(ndir, lrwork), iwork(liwork))
  allocate(work_fd(lwork), rwork_fd(lrwork))

  ap = ap0
  call zhpevd(jobz, uplo, n, ap, w_ref, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
  if (info /= 0) then
    write(*,*) 'FAIL: ZHPEVD reference info =', info
    stop 1
  end if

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
  call zhpevd_dv(jobz, uplo, n, ap, apd, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: ZHPEVD_DV info =', info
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
      call zhpevd(jobz, uplo, n, ap_plus, w_plus, z, ldz, work_fd, lwork, rwork_fd, lrwork, iwork, liwork, info)
      if (info /= 0) cycle
      call zhpevd(jobz, uplo, n, ap_minus, w_minus, z, ldz, work_fd, lwork, rwork_fd, lrwork, iwork, liwork, info)
      if (info /= 0) cycle

      rel_err = abs((w_plus(i) - w_minus(i)) / (2.0d0 * h) - wd(idir, i)) / &
          max(1.0d0, abs((w_plus(i)-w_minus(i))/(2.0d0*h)), abs(wd(idir, i)))
      max_err = max(max_err, rel_err)
      n_ok = n_ok + 1
      if (rel_err > tol_fd) then
        write(*,*) 'FAIL: ZHPEVD_DV FD check idir=', idir, ' i=', i, ' rel_err=', rel_err
        stop 1
      end if
    end do
  end do

  if (n_ok == 0) then
    write(*,*) 'FAIL: No eigenvalue derivatives validated'
    stop 1
  end if
  write(*,*) 'PASS: ZHPEVD_DV eigenvalue derivatives agree with FD (max rel err', max_err, ')'
  deallocate(work, workd, rwork, rworkd, iwork, work_fd, rwork_fd)
end program test_zhpevd_dv
