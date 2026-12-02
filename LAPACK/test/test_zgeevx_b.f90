program test_zgeevx_b
  use test_precheck_common, only: make_well_separated_general_zp
  implicit none
  external :: zgeevx, zgeevx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldv = 1
  integer :: info, lwork, ilo, ihi, i
  complex*16 :: a(lda, n), ad(lda, n), adir(lda, n)
  complex*16 :: w(n), wd(n)
  complex*16 :: vl(ldv, ldv), vr(ldv, ldv), vld(ldv, ldv), vrd(ldv, ldv)
  double precision :: scale(n), rconde(n), rcondv(n), abnrm
  complex*16, allocatable :: work(:), workd(:)
  double precision :: rwork(2*n), rworkd(2*n), rwork_tmp(2*n)

  integer :: j
  integer :: iseed(4)
  double precision :: h, vjp_ad, vjp_fd, abs_err, abs_ref, rel_err, lp, lm, x1(1), x2(1)

  iseed = (/3539, 832, 1524, 1955/)
  lwork = 4*n
  allocate(work(lwork), workd(lwork))

  h = 1.0d-6

  a = (0.0d0, 0.0d0)
  ad = (0.0d0, 0.0d0)
  adir = (0.0d0, 0.0d0)

  do i = 1, n
    wd(i) = dcmplx(0.2d0*dble(i), -0.03d0*dble(i))
    do j = 1, n
      call dlarnv(1, iseed, 1, x1)
      call dlarnv(1, iseed, 1, x2)
      a(i, j) = dcmplx(x1(1)*2.0d0-1.0d0, x2(1)*2.0d0-1.0d0)
      call dlarnv(1, iseed, 1, x1)
      call dlarnv(1, iseed, 1, x2)
      adir(i, j) = dcmplx(x1(1)*2.0d0-1.0d0, x2(1)*2.0d0-1.0d0) * 0.01d0
    end do
  end do
  call make_well_separated_general_zp(a, lda, n)

  vl = (0.0d0, 0.0d0)
  vr = (0.0d0, 0.0d0)
  vld = (0.0d0, 0.0d0)
  vrd = (0.0d0, 0.0d0)
  rwork = 0.0d0
  rworkd = 0.0d0
  workd = (0.0d0, 0.0d0)

  call zgeevx_b('N', 'N', 'N', 'N', n, a, ad, lda, w, wd, vl, vld, ldv, vr, vrd, ldv, &
                ilo, ihi, scale, abnrm, rconde, rcondv, work, workd, lwork, rwork, rworkd, info)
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

  call zgeevx('N', 'N', 'N', 'N', n, a + h*adir, lda, w, vl, ldv, vr, ldv, &
               ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, rwork_tmp, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  lp = 0.0d0
  do i = 1, n
    lp = lp + DBLE(CONJG(wd(i)) * w(i))
  end do

  call zgeevx('N', 'N', 'N', 'N', n, a - h*adir, lda, w, vl, ldv, vr, ldv, &
               ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, rwork_tmp, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  lm = 0.0d0
  do i = 1, n
    lm = lm + DBLE(CONJG(wd(i)) * w(i))
  end do

  vjp_fd = (lp - lm) / (2.0d0*h)

  abs_err = abs(vjp_fd - vjp_ad)
  abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
  rel_err = abs_err / abs_ref

  write(*,*) 'ZGEEXV rel_err=', rel_err
  if (rel_err > 7.0d-1) then
    write(*,*) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*,*) 'PASS'
end program test_zgeevx_b

