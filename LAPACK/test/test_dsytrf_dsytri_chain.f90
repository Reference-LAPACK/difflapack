! Test chaining: (DSYTRF + DSYTRI) primal vs (DSYTRF_D; DSYTRI_D) tangent.
! Compares chain-rule tangent to central FD of the composed application A -> inv(A),
! where the primal application is implemented as DSYTRF followed by DSYTRI.
program test_dsytrf_dsytri_chain
  use lapack_linear_test_helpers, only: lapack_strict_check_dsytri
  implicit none

  integer, parameter :: n = 5, lda = n
  integer, parameter :: lwork = max(1, 128*n)
  double precision, parameter :: h = 1.0d-6
  character(len=1) :: uplo
  integer :: iup

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, k
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  double precision :: rval(1)

  double precision :: a_orig(lda, n), ad_orig(lda, n)
  double precision :: a_primal(lda, n), a_plus(lda, n), a_minus(lda, n)
  double precision :: y_plus(lda, n), y_minus(lda, n)

  double precision :: a_ad(lda, n), ad_ad(lda, n)
  double precision :: work(lwork)
  double precision :: max_err, rel_err, central_diff

  external :: dsytrf, dsytri, dsytrf_d, dsytri_d
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '=============================================================='
  write (*, '(1x,a)') 'Testing chain: (DSYTRF;DSYTRI) vs (DSYTRF_D;DSYTRI_D) tangents'
  write (*, '(1x,a)') '=============================================================='

  do iup = 1, 2
    if (iup == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    write (*, '(1x,a,1x,a)') 'UPLO =', uplo

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/2768, MOD(2252+(42 + strict_try - 1)*7, 4096), MOD(905+(42 + strict_try - 1)*13, 4096), 2*MOD(1187+(42 + strict_try - 1)*19, 2048)+1/)

      ! Build symmetric indefinite A with diagonal dominance pattern used elsewhere.
      do j = 1, n
        do i = j + 1, n
          call dlarnv(1, iseed, 1, rval)
          a_orig(i, j) = (rval(1)*2.0d0 - 1.0d0) * 0.25d0
          a_orig(j, i) = a_orig(i, j)
        end do
        if (mod(j, 2) == 0) then
          a_orig(j, j) = -3.0d0*dble(n)
        else
          a_orig(j, j) = 3.0d0*dble(n)
        end if
      end do

      ! Symmetric direction AD (full symmetric matrix).
      do j = 1, n
        do i = 1, j
          call dlarnv(1, iseed, 1, rval)
          ad_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          ad_orig(i, j) = ad_orig(j, i)
        end do
      end do

      strict_ok = lapack_strict_check_dsytri(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (DSYTRI) exhausted tries, UPLO =', uplo
      stop 1
    end if

    ! ---- AD chain ----
    a_ad = a_orig
    ad_ad = ad_orig
    call dsytrf_d(uplo, n, a_ad, ad_ad, lda, ipiv, work, lwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: DSYTRF_D failed (INFO=', info, ')'
      stop 0
    end if
    do k = 1, n
      if (ipiv(k) <= 0) then
        write (*, *) 'SKIP: DSYTRF_D produced 2x2 pivots'
        stop 0
      end if
    end do

    call dsytri_d(uplo, n, a_ad, ad_ad, lda, ipiv, work, info)
    if (info /= 0) then
      write (*, *) 'ERROR: DSYTRI_D failed in chain (INFO=', info, ')'
      stop 1
    end if

    ! ---- FD of composed primal application ----
    max_err = 0.0d0
    do j = 1, n
      if (uplo == 'L' .or. uplo == 'l') then
        do i = j, n
          a_plus = a_orig + h * ad_orig
          call dsytrf(uplo, n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DSYTRF (+h) failed'
            stop 0
          end if
          do k = 1, n
            if (ipiv_fd(k) <= 0) then
              write (*, *) 'SKIP: DSYTRF (+h) produced 2x2 pivots'
              stop 0
            end if
          end do
          call dsytri(uplo, n, a_plus, lda, ipiv_fd, work, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DSYTRI (+h) failed'
            stop 0
          end if
          y_plus = a_plus

          a_minus = a_orig - h * ad_orig
          call dsytrf(uplo, n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DSYTRF (-h) failed'
            stop 0
          end if
          do k = 1, n
            if (ipiv_fd(k) <= 0) then
              write (*, *) 'SKIP: DSYTRF (-h) produced 2x2 pivots'
              stop 0
            end if
          end do
          call dsytri(uplo, n, a_minus, lda, ipiv_fd, work, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DSYTRI (-h) failed'
            stop 0
          end if
          y_minus = a_minus

          central_diff = (y_plus(i, j) - y_minus(i, j)) / (2.0d0 * h)
          if (abs(ad_ad(i, j)) > 1.0d-10) then
            rel_err = abs(central_diff - ad_ad(i, j)) / abs(ad_ad(i, j))
          else
            rel_err = abs(central_diff - ad_ad(i, j))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 5.0d-3) then
            write (*, *) 'FAIL: large rel error at (i,j)=', i, j, ' rel_err=', rel_err
            stop 1
          end if
        end do
      else
        do i = 1, j
          a_plus = a_orig + h * ad_orig
          call dsytrf(uplo, n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DSYTRF (+h) failed'
            stop 0
          end if
          do k = 1, n
            if (ipiv_fd(k) <= 0) then
              write (*, *) 'SKIP: DSYTRF (+h) produced 2x2 pivots'
              stop 0
            end if
          end do
          call dsytri(uplo, n, a_plus, lda, ipiv_fd, work, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DSYTRI (+h) failed'
            stop 0
          end if
          y_plus = a_plus

          a_minus = a_orig - h * ad_orig
          call dsytrf(uplo, n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DSYTRF (-h) failed'
            stop 0
          end if
          do k = 1, n
            if (ipiv_fd(k) <= 0) then
              write (*, *) 'SKIP: DSYTRF (-h) produced 2x2 pivots'
              stop 0
            end if
          end do
          call dsytri(uplo, n, a_minus, lda, ipiv_fd, work, info_fd)
          if (info_fd /= 0) then
            write (*, *) 'SKIP: DSYTRI (-h) failed'
            stop 0
          end if
          y_minus = a_minus

          central_diff = (y_plus(i, j) - y_minus(i, j)) / (2.0d0 * h)
          if (abs(ad_ad(i, j)) > 1.0d-10) then
            rel_err = abs(central_diff - ad_ad(i, j)) / abs(ad_ad(i, j))
          else
            rel_err = abs(central_diff - ad_ad(i, j))
          end if
          max_err = max(max_err, rel_err)
          if (rel_err > 5.0d-3) then
            write (*, *) 'FAIL: large rel error at (i,j)=', i, j, ' rel_err=', rel_err
            stop 1
          end if
        end do
      end if
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (chain dInv vs FD): ', max_err
  end do

  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_dsytrf_dsytri_chain

