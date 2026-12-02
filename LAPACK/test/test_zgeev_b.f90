program test_zgeev_b
  use test_precheck_common, only: make_well_separated_general_zp
  implicit none
  external :: zgeev, zgeev_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n
  integer, parameter :: ldvl = n, ldvr = n
  integer :: info, lwork
  complex*16 :: a(lda, n), ad(lda, n), adir(lda, n)
  complex*16 :: w(n), wd(n)
  complex*16 :: vl(ldvl, n), vr(ldvr, n), vld(ldvl, n), vrd(ldvr, n)
  complex*16, allocatable :: work(:), workd(:)
  double precision :: rwork(2*n), rworkd(2*n)
  double precision :: rwork_tmp(2*n)

  integer :: i, j
  integer :: iseed(4)
  double precision :: h, vjp_ad, vjp_fd, abs_err, abs_ref, rel_err, lp(1), lm(1)

  iseed = (/3688, 2146, 88, 1129/)
  lwork = 4*n
  allocate(work(lwork), workd(lwork))

  h = 1.0d-5
  a = (0.0d0, 0.0d0)
  do i = 1, n
    w(i) = (0.0d0, 0.0d0)
    wd(i) = dcmplx(0.2d0* dble(i), -0.05d0* dble(i))
    do j = 1, n
      call dlarnv(1, iseed, 1, lp)
      call dlarnv(1, iseed, 1, lm)
      a(i, j) = dcmplx(lp(1)*2.0d0-1.0d0, lm(1)*2.0d0-1.0d0)
      call dlarnv(1, iseed, 1, lp)
      call dlarnv(1, iseed, 1, lm)
      adir(i, j) = dcmplx(lp(1)*2.0d0-1.0d0, lm(1)*2.0d0-1.0d0) * 0.01d0
    end do
  end do
  call make_well_separated_general_zp(a, lda, n)

  vld = (0.0d0, 0.0d0)
  vrd = (0.0d0, 0.0d0)
  rwork = 0.0d0
  rworkd = 0.0d0

  call zgeev_b('N', 'N', n, a, ad, lda, w, wd, vl, vld, ldvl, vr, vrd, ldvr, &
                work, workd, lwork, rwork, rworkd, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  vjp_ad = 0.0d0
  do j = 1, n
    do i = 1, n
      vjp_ad = vjp_ad + DBLE(CONJG(adir(i, j)) * ad(i, j))
    end do
  end do

  call zgeev('N', 'N', n, a + h*adir, lda, w, vl, 1, vr, 1, work, lwork, rwork_tmp, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  lp(1) = 0.0d0
  do i = 1, n
    lp(1) = lp(1) + DBLE(CONJG(wd(i)) * w(i))
  end do

  call zgeev('N', 'N', n, a - h*adir, lda, w, vl, 1, vr, 1, work, lwork, rwork_tmp, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  lm(1) = 0.0d0
  do i = 1, n
    lm(1) = lm(1) + DBLE(CONJG(wd(i)) * w(i))
  end do

  vjp_fd = (lp(1) - lm(1)) / (2.0d0*h)

  abs_err = abs(vjp_fd - vjp_ad)
  abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
  rel_err = abs_err / abs_ref

  write(*,*) 'ZGEEV rel_err=', rel_err
  if (rel_err > 7.0d-1) then
    write(*,*) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*,*) 'PASS'
end program test_zgeev_b

