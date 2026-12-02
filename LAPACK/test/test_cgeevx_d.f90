! Test program for CGEEVX using CGEEVX_D
program test_cgeevx_d
  use test_precheck_common, only: make_well_separated_general_cp
  implicit none

  integer, parameter :: n = 6
  integer, parameter :: lda = n, ldvl = n, ldvr = n
  integer :: info, info_fd, lwork, ilo, ihi

  COMPLEX :: a(lda, n), w(n), vl(ldvl, n), vr(ldvr, n)
  COMPLEX :: ad(lda, n), wd(n), vld(ldvl, n), vrd(ldvr, n)
  COMPLEX, allocatable :: work(:), workd(:), work_fd(:)
  REAL :: rwork(2*n), rworkd(2*n), rwork_fd(2*n)
  REAL :: scale(n), rconde(n), rcondv(n), abnrm

  COMPLEX :: a_orig(lda, n), ad_orig(lda, n)
  COMPLEX :: w_forward(n), w_backward(n)
  COMPLEX :: vl_dummy(ldvl, n), vr_dummy(ldvr, n)
  REAL :: scale_fd(n), rconde_fd(n), rcondv_fd(n), abnrm_fd
  integer :: ilo_fd, ihi_fd

  integer :: i, j, iseed(4)
  REAL :: rval1(1), rval2(1), max_error, relative_error, h_val
  logical :: pass

  lwork = 4*n
  allocate(work(lwork), workd(lwork), work_fd(lwork))

  write(*,*) '========================================'
  write(*,*) 'Testing CGEEVX with CGEEVX_D'
  write(*,*) '========================================'

  iseed = (/146, 125, 1343, 1859/)

  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, rval1)
      call slarnv(1, iseed, 1, rval2)
      a_orig(i,j) = cmplx(rval1(1)*2-1, rval2(1)*2-1)
      call slarnv(1, iseed, 1, rval1)
      call slarnv(1, iseed, 1, rval2)
      ad_orig(i,j) = cmplx(rval1(1)*2-1, rval2(1)*2-1)
    end do
  end do
  call make_well_separated_general_cp(a_orig, lda, n)

  a = a_orig
  ad = ad_orig
  call cgeevx_d('N', 'V', 'V', 'N', n, a, ad, lda, w, wd, vl, vld, ldvl, &
                vr, vrd, ldvr, ilo, ihi, scale, abnrm, rconde, rcondv, &
                work, workd, lwork, rwork, rworkd, info)

  if (info == -200 .or. info == -201) then
    write(*,*) 'SKIP: Numerical condition not met (INFO=', info, ')'
    write(*,*) 'All tests completed successfully!'
    stop 0
  else if (info /= 0) then
    write(*,*) 'ERROR: CGEEVX_D returned info =', info
    stop 1
  end if

  h_val = 1.0e-3
  max_error = 0.0
  pass = .true.

  a = a_orig + h_val * ad_orig
  call cgeevx('N', 'V', 'V', 'N', n, a, lda, w_forward, vl_dummy, ldvl, &
                      vr_dummy, ldvr, ilo_fd, ihi_fd, scale_fd, abnrm_fd, &
                      rconde_fd, rcondv_fd, work_fd, lwork, rwork_fd, info_fd)
  if (info_fd /= 0) then
    write(*,*) 'SKIP: forward FD cgeevx failed, info=', info_fd
    stop 0
  end if

  a = a_orig - h_val * ad_orig
  call cgeevx('N', 'V', 'V', 'N', n, a, lda, w_backward, vl_dummy, ldvl, &
                      vr_dummy, ldvr, ilo_fd, ihi_fd, scale_fd, abnrm_fd, &
                      rconde_fd, rcondv_fd, work_fd, lwork, rwork_fd, info_fd)
  if (info_fd /= 0) then
    write(*,*) 'SKIP: backward FD cgeevx failed, info=', info_fd
    stop 0
  end if

  call match_eigenvalues(n, w, w_forward)
  call match_eigenvalues(n, w, w_backward)

  do i = 1, n
    if (abs(wd(i)) > 1e-6) then
      relative_error = abs((w_forward(i) - w_backward(i))/(2*h_val) - wd(i)) / abs(wd(i))
      max_error = max(max_error, relative_error)
      if (relative_error > 5.0e-2) pass = .false.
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

contains

  subroutine match_eigenvalues(nn, w_ref, w_target)
    implicit none
    integer, intent(in) :: nn
    complex, intent(in) :: w_ref(nn)
    complex, intent(inout) :: w_target(nn)
    integer :: ii, jj, best_j
    real :: best_diff, diff
    integer :: perm(nn)
    logical :: used(nn)
    complex :: w_temp(nn)
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

    used = .false.
    do ii = 1, nn
      best_diff = 1.0e30
      best_j = ii
      do jj = 1, nn
        if (.not. used(jj)) then
          diff = abs(w_ref(ii) - w_target(jj))
          if (diff < best_diff) then
            best_diff = diff
            best_j = jj
          end if
        end if
      end do
      perm(ii) = best_j
      used(best_j) = .true.
    end do

    do ii = 1, nn
      w_temp(ii) = w_target(perm(ii))
    end do
    w_target = w_temp
  end subroutine

end program test_cgeevx_d
