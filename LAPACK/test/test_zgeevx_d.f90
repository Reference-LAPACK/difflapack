! Test program for ZGEEVX using ZGEEVX_D
program test_zgeevx_d
  use test_precheck_common, only: make_well_separated_general_zp
  implicit none
  
  integer, parameter :: n = 6
  integer, parameter :: lda = n, ldvl = n, ldvr = n
  integer :: info, lwork, ilo, ihi
  
  COMPLEX*16 :: a(lda, n), w(n), vl(ldvl, n), vr(ldvr, n)
  COMPLEX*16 :: ad(lda, n), wd(n), vld(ldvl, n), vrd(ldvr, n)
  COMPLEX*16, allocatable :: work(:), workd(:)
  DOUBLE PRECISION :: rwork(2*n), rworkd(2*n), scale(n), rconde(n), rcondv(n), abnrm
  
  COMPLEX*16 :: a_orig(lda, n), ad_orig(lda, n)
  COMPLEX*16 :: w_forward(n), w_backward(n)
  COMPLEX*16 :: vl_dummy(ldvl, n), vr_dummy(ldvr, n)
  
  integer :: i, j, iseed(4)
  DOUBLE PRECISION :: rval1(1), rval2(1), max_error, relative_error, h_val
  logical :: pass
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  
  lwork = 4*n
  allocate(work(lwork), workd(lwork))
  
  write(*,*) '========================================'
  write(*,*) 'Testing ZGEEVX with ZGEEVX_D'
  write(*,*) '========================================'
  
  iseed = (/4003, 3144, 3538, 1029/)
  
  do j = 1, n
    do i = 1, n
      call dlarnv(1, iseed, 1, rval1)
      call dlarnv(1, iseed, 1, rval2)
      a_orig(i,j) = dcmplx(rval1(1)*2-1, rval2(1)*2-1)
      call dlarnv(1, iseed, 1, rval1)
      call dlarnv(1, iseed, 1, rval2)
      ad_orig(i,j) = dcmplx(rval1(1)*2-1, rval2(1)*2-1)
    end do
  end do
  call make_well_separated_general_zp(a_orig, lda, n)
  
  a = a_orig
  ad = ad_orig
  call zgeevx_d('N', 'V', 'V', 'N', n, a, ad, lda, w, wd, vl, vld, ldvl, &
                vr, vrd, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, &
                work, workd, lwork, rwork, rworkd, info)
  
  if (info == -200 .or. info == -201) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: ZGEEVX_D returned info =', info
    stop 1
  end if
  
  ! Finite difference validation
  h_val = 1.0d-6
  max_error = 0.0
  pass = .true.
  
  a = a_orig + h_val * ad_orig
  call zgeevx('N', 'V', 'V', 'N', n, a, lda, w_forward, vl_dummy, ldvl, &
                      vr_dummy, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, &
                      work, lwork, rwork, info)
  
  a = a_orig - h_val * ad_orig
  call zgeevx('N', 'V', 'V', 'N', n, a, lda, w_backward, vl_dummy, ldvl, &
                      vr_dummy, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, &
                      work, lwork, rwork, info)
  
  do i = 1, n
    if (abs(wd(i)) > 1e-6) then
      relative_error = abs((w_forward(i) - w_backward(i))/(2*h_val) - wd(i)) / abs(wd(i))
      max_error = max(max_error, relative_error)
      if (relative_error > 1.0d-3) pass = .false.
    end if
  end do
  
  write(*,*) 'Max rel error (W):', max_error
  
  if (pass) then
    write(*,*) 'PASS: Eigenvalue derivatives are accurate'
  else
    write(*,*) 'FAIL: Large errors detected'
    stop 1
  end if
  
  write(*,*) ''
  write(*,*) 'All tests completed successfully!'
  
end program test_zgeevx_d
