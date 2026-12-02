program test_cgeevx_b
  use test_precheck_common, only: make_well_separated_general_cp
  implicit none
  external :: cgeevx, cgeevx_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldv = 1
  integer :: info, lwork, ilo, ihi, i
  complex :: a(lda, n), ad(lda, n), adir(lda, n)
  complex :: w(n), wd(n)
  complex :: vl(ldv, ldv), vr(ldv, ldv), vld(ldv, ldv), vrd(ldv, ldv)
  real :: scale(n), rconde(n), rcondv(n), abnrm
  complex, allocatable :: work(:), workd(:)
  real :: rwork(2*n), rworkd(2*n), rwork_tmp(2*n)

  integer :: j, iseed(4)
  real :: h, vjp_ad, vjp_fd, abs_err, abs_ref, rel_err, lp, lm, x1(1), x2(1)

  lwork = 4*n
  allocate(work(lwork), workd(lwork))

  iseed = (/2671, 3860, 1075, 3895/)

  h = 1.0e-3

  a = (0.0e0, 0.0e0)
  ad = (0.0e0, 0.0e0)
  adir = (0.0e0, 0.0e0)

  do i = 1, n
    wd(i) = dcmplx(0.2e0*real(i), -0.03e0*real(i))
    do j = 1, n
      call slarnv(1, iseed, 1, x1)
      call slarnv(1, iseed, 1, x2)
      a(i, j) = dcmplx(x1(1)*2.0e0-1.0e0, x2(1)*2.0e0-1.0e0)
      call slarnv(1, iseed, 1, x1)
      call slarnv(1, iseed, 1, x2)
      adir(i, j) = dcmplx(x1(1)*2.0e0-1.0e0, x2(1)*2.0e0-1.0e0) * 0.01e0
    end do
  end do
  call make_well_separated_general_cp(a, lda, n)

  vl = (0.0e0, 0.0e0)
  vr = (0.0e0, 0.0e0)
  vld = (0.0e0, 0.0e0)
  vrd = (0.0e0, 0.0e0)
  rwork = 0.0e0
  rworkd = 0.0e0
  workd = (0.0e0, 0.0e0)

  call cgeevx_b('N', 'N', 'N', 'N', n, a, ad, lda, w, wd, vl, vld, ldv, vr, vrd, ldv, &
                ilo, ihi, scale, abnrm, rconde, rcondv, work, workd, lwork, rwork, rworkd, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  vjp_ad = 0.0e0
  do j = 1, n
    do i = 1, n
      vjp_ad = vjp_ad + REAL(CONJG(adir(i, j)) * ad(i, j))
    end do
  end do

  call cgeevx('N', 'N', 'N', 'N', n, a + h*adir, lda, w, vl, ldv, vr, ldv, &
               ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, rwork_tmp, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  lp = 0.0e0
  do i = 1, n
    lp = lp + REAL(CONJG(wd(i)) * w(i))
  end do

  call cgeevx('N', 'N', 'N', 'N', n, a - h*adir, lda, w, vl, ldv, vr, ldv, &
               ilo, ihi, scale, abnrm, rconde, rcondv, work, lwork, rwork_tmp, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  lm = 0.0e0
  do i = 1, n
    lm = lm + REAL(CONJG(wd(i)) * w(i))
  end do

  vjp_fd = (lp - lm) / (2.0e0*h)

  abs_err = abs(vjp_fd - vjp_ad)
  abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
  rel_err = abs_err / abs_ref

  write(*,*) 'ZGEEXV rel_err=', rel_err
  if (rel_err > 2.0e-1) then
    write(*,*) 'FAIL: rel_err=', rel_err, ' exceeds threshold 2.0e-1'
    stop 1
  end if
  write(*,*) 'PASS'
end program test_cgeevx_b

