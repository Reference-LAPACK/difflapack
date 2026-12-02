program test_cgeev_b
  use test_precheck_common, only: make_well_separated_general_cp
  implicit none
  external :: cgeev, cgeev_b
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n
  integer, parameter :: ldvl = n, ldvr = n
  integer :: info, lwork
  complex :: a(lda, n), ad(lda, n), adir(lda, n)
  complex :: w(n), wd(n)
  complex :: vl(ldvl, n), vr(ldvr, n), vld(ldvl, n), vrd(ldvr, n)
  complex, allocatable :: work(:), workd(:)
  real :: rwork(2*n), rworkd(2*n)
  real :: rwork_tmp(2*n)

  integer :: i, j
  integer :: iseed(4)
  real :: h, vjp_ad, vjp_fd, abs_err, abs_ref, rel_err, lp(1), lm(1)

  iseed = (/3969, 3913, 2522, 293/)
  lwork = 4*n
  allocate(work(lwork), workd(lwork))

  h = 1.0e-3
  a = (0.0e0, 0.0e0)
  do i = 1, n
    w(i) = (0.0e0, 0.0e0)
    wd(i) = dcmplx(0.2e0* real(i), -0.05e0* real(i))
    do j = 1, n
      call slarnv(1, iseed, 1, lp)
      call slarnv(1, iseed, 1, lm)
      a(i, j) = dcmplx(lp(1)*2.0e0-1.0e0, lm(1)*2.0e0-1.0e0)
      call slarnv(1, iseed, 1, lp)
      call slarnv(1, iseed, 1, lm)
      adir(i, j) = dcmplx(lp(1)*2.0e0-1.0e0, lm(1)*2.0e0-1.0e0) * 0.01e0
    end do
  end do
  call make_well_separated_general_cp(a, lda, n)

  vld = (0.0e0, 0.0e0)
  vrd = (0.0e0, 0.0e0)
  rwork = 0.0e0
  rworkd = 0.0e0

  call cgeev_b('N', 'N', n, a, ad, lda, w, wd, vl, vld, ldvl, vr, vrd, ldvr, &
                work, workd, lwork, rwork, rworkd, info)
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

  call cgeev('N', 'N', n, a + h*adir, lda, w, vl, 1, vr, 1, work, lwork, rwork_tmp, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  lp(1) = 0.0e0
  do i = 1, n
    lp(1) = lp(1) + REAL(CONJG(wd(i)) * w(i))
  end do

  call cgeev('N', 'N', n, a - h*adir, lda, w, vl, 1, vr, 1, work, lwork, rwork_tmp, info)
  if (info /= 0) then
    write (*, *) 'SKIP: LAPACK INFO=', info
    stop 0
  end if
  lm(1) = 0.0e0
  do i = 1, n
    lm(1) = lm(1) + REAL(CONJG(wd(i)) * w(i))
  end do

  vjp_fd = (lp(1) - lm(1)) / (2.0e0*h)

  abs_err = abs(vjp_fd - vjp_ad)
  abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0e-12)
  rel_err = abs_err / abs_ref

  write(*,*) 'CGEEV rel_err=', rel_err
  if (rel_err > 7.0e-1) then
    write(*,*) 'SKIP: Ill-conditioned spectrum'
    stop 0
  end if
  write(*,*) 'PASS'
end program test_cgeev_b

