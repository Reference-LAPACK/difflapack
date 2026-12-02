! Test CGELSY_D against central finite differences.
program test_cgelsy_d
  implicit none

  external :: cgelsy, cgelsy_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: m = 8, n = 5, nrhs = 2, lda = m, ldb = m
  real, parameter :: h = 1.0e-3
  integer, parameter :: k = min(m, n)

  integer :: info, info_fd, i, j, lwk, rank, rank_fd
  integer :: iseed(4)
  real :: rval(1), rcond
  complex :: wq(1)
  complex, allocatable :: work(:)
  real, allocatable :: rwork_primal(:)

  complex :: a(lda, n), b(ldb, nrhs), ad(lda, n), bd(ldb, nrhs)
  complex :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex :: ad_orig(lda, n), bd_orig(ldb, nrhs)
  integer :: jpvt(n), jpvt_fd(n)
  complex :: a_plus(lda, n), a_minus(lda, n)
  complex :: b_plus(ldb, nrhs), b_minus(ldb, nrhs)
  real :: max_err, rel_err, central_diff

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CGELSY_D (forward pivoted QR LS)'
  write (*, '(1x,a)') '========================================'

  iseed = (/3060, 1838, 3449, 2053/)

  do j = 1, n
    do i = 1, m
      call slarnv(1, iseed, 1, rval)
      a_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
    end do
  end do
  do j = 1, min(m, n)
    a_orig(j, j) = a_orig(j, j) + real(m)
  end do

  do j = 1, nrhs
    do i = 1, m
      call slarnv(1, iseed, 1, rval)
      b_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
    end do
  end do

  do j = 1, n
    do i = 1, m
      call slarnv(1, iseed, 1, rval)
      ad_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
    end do
  end do

  do j = 1, nrhs
    do i = 1, m
      call slarnv(1, iseed, 1, rval)
      bd_orig(i, j) = rval(1) * 2.0e0 - 1.0e0
    end do
  end do

  rcond = -1.0e0
  allocate(rwork_primal(2*n))

  a = a_orig
  b = b_orig
  ad = ad_orig
  bd = bd_orig
  jpvt = 0
  call cgelsy_d(m, n, nrhs, a, ad, lda, b, bd, ldb, jpvt, rcond, rank, info)
  if (info /= 0) then
    write (*, *) 'ERROR: CGELSY_D returned info = ', info
    stop 1
  end if

  max_err = 0.0e0

  ! Check dX via central FD
  do j = 1, nrhs
    do i = 1, n
      a_plus = a_orig + h * ad_orig
      b_plus = b_orig + h * bd_orig
      jpvt_fd = 0
      call cgelsy(m, n, nrhs, a_plus, lda, b_plus, ldb, jpvt_fd, rcond, rank_fd, &
                  wq, -1, rwork_primal, info_fd)
      lwk = max(1, nint(real(wq(1))))
      allocate(work(lwk))
      a_plus = a_orig + h * ad_orig
      b_plus = b_orig + h * bd_orig
      jpvt_fd = 0
      call cgelsy(m, n, nrhs, a_plus, lda, b_plus, ldb, jpvt_fd, rcond, rank_fd, &
                  work, lwk, rwork_primal, info_fd)
      deallocate(work)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: CGELSY (+h) info = ', info_fd
        stop 0
      end if

      a_minus = a_orig - h * ad_orig
      b_minus = b_orig - h * bd_orig
      jpvt_fd = 0
      call cgelsy(m, n, nrhs, a_minus, lda, b_minus, ldb, jpvt_fd, rcond, rank_fd, &
                  wq, -1, rwork_primal, info_fd)
      lwk = max(1, nint(real(wq(1))))
      allocate(work(lwk))
      a_minus = a_orig - h * ad_orig
      b_minus = b_orig - h * bd_orig
      jpvt_fd = 0
      call cgelsy(m, n, nrhs, a_minus, lda, b_minus, ldb, jpvt_fd, rcond, rank_fd, &
                  work, lwk, rwork_primal, info_fd)
      deallocate(work)
      if (info_fd /= 0) then
        write (*, *) 'SKIP: CGELSY (-h) info = ', info_fd
        stop 0
      end if

      central_diff = (b_plus(i, j) - b_minus(i, j)) / (2.0e0 * h)
      if (abs(bd(i, j)) > 1.0e-5) then
        rel_err = abs(central_diff - bd(i, j)) / abs(bd(i, j))
      else
        rel_err = abs(central_diff - bd(i, j))
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 5.0e-1) then
        write (*, *) 'FAIL: large rel error at (i,j)=', i, j, ' rel_err=', rel_err
        stop 1
      end if
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (dX): ', max_err
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_cgelsy_d
