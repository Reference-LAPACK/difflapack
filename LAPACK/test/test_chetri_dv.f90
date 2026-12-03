! Vector forward test: CHETRI_DV vs central FD.
program test_chetri_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_chetri
  implicit none

  integer, parameter :: n = 4, lda = n, ndir = 2
  integer, parameter :: lwork = max(1, 128*n)
  real, parameter :: h = 1.0e-3
  character(len=1) :: uplo
  integer :: iup

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, k, idir, ii, jj
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  real :: rr(1), ri(1)
  ! Tapenade-style vector layout: leading dimension is direction
  COMPLEX :: a(lda, n), ad(ndir, lda, n)
  COMPLEX :: a_orig(lda, n), ad_orig(ndir, lda, n)
  COMPLEX :: a_plus(lda, n), a_minus(lda, n)
  COMPLEX :: y_plus(lda, n), y_minus(lda, n)
  COMPLEX :: work(lwork)
  real :: rel_err, max_err
  complex :: central_diff_c

  external :: chetrf, chetrf_dv, chetri, CHETRI_DV
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CHETRI_DV (vector forward)'
  write (*, '(1x,a)') '========================================'

  do iup = 1, 2
    if (iup == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    write (*, '(1x,a,1x,a)') 'UPLO =', uplo

    strict_ok = .false.
    do strict_try = 1, strict_mat_max_try
      iseed = (/812, MOD(3092+(42 + strict_try - 1)*7, 4096), MOD(2620+(42 + strict_try - 1)*13, 4096), 2*MOD(1771+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = j + 1, n
        call slarnv(1, iseed, 1, rr)
        call slarnv(1, iseed, 1, ri)
        a_orig(i, j) = cmplx((rr(1)*2.0e0 - 1.0e0) * 0.25e0, (ri(1)*2.0e0 - 1.0e0) * 0.25e0, 4)
        a_orig(j, i) = CONJG(a_orig(i, j))
      end do
      if (mod(j, 2) == 0) then
        a_orig(j, j) = -3.0e0*real(n)
      else
        a_orig(j, j) = 3.0e0*real(n)
      end if
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, j
          call slarnv(1, iseed, 1, rr)
          call slarnv(1, iseed, 1, ri)
          ad_orig(idir, i, j) = cmplx(rr(1) * 2.0e0 - 1.0e0, ri(1) * 2.0e0 - 1.0e0, 4)
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          ad_orig(idir, i, j) = ad_orig(idir, j, i)
        end do
      end do
    end do

      strict_ok = lapack_strict_check_chetri(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (CHETRI) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    ad = ad_orig
    call chetrf_dv(uplo, n, a, ad, lda, ipiv, work, lwork, info, ndir)
    if (info /= 0) then
      write (*, *) 'SKIP: CHETRF_DV failed'
      stop 0
    end if
    do k = 1, n
      if (ipiv(k) <= 0) then
        write (*, *) 'SKIP: CHETRF_DV produced 2x2 pivots'
        stop 0
      end if
    end do

    call CHETRI_DV(uplo, n, a, ad, lda, ipiv, work, info, ndir)
    if (info /= 0) then
      write (*, *) 'ERROR: CHETRI_DV returned info = ', info
      stop 1
    end if

    max_err = 0.0e0
    do idir = 1, ndir
      do j = 1, n
        if (uplo == 'L' .or. uplo == 'l') then
          do i = j, n
        do jj = 1, n
          do ii = 1, n
            a_plus(ii, jj) = a_orig(ii, jj) + h * ad_orig(idir, ii, jj)
          end do
        end do
        call chetrf(uplo, n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: CHETRF (+h) failed'
          stop 0
        end if
        do k = 1, n
          if (ipiv_fd(k) <= 0) then
            write (*, *) 'SKIP: CHETRF (+h) produced 2x2 pivots'
            stop 0
          end if
        end do
        call chetri(uplo, n, a_plus, lda, ipiv_fd, work, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: CHETRI (+h) failed'
          stop 0
        end if
        y_plus = a_plus

        do jj = 1, n
          do ii = 1, n
            a_minus(ii, jj) = a_orig(ii, jj) - h * ad_orig(idir, ii, jj)
          end do
        end do
        call chetrf(uplo, n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: CHETRF (-h) failed'
          stop 0
        end if
        do k = 1, n
          if (ipiv_fd(k) <= 0) then
            write (*, *) 'SKIP: CHETRF (-h) produced 2x2 pivots'
            stop 0
          end if
        end do
        call chetri(uplo, n, a_minus, lda, ipiv_fd, work, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: CHETRI (-h) failed'
          stop 0
        end if
        y_minus = a_minus

        central_diff_c = (y_plus(i, j) - y_minus(i, j)) / cmplx(2.0e0 * h, 0.0e0)
        rel_err = abs(central_diff_c - ad(idir, i, j)) / max(abs(ad(idir, i, j)), 1.0e-5)
        max_err = max(max_err, rel_err)
        if (rel_err > 2.0e-1) then
          write (*, *) 'FAIL: large rel error (idir,i,j)=', idir, i, j, ' rel_err=', rel_err
          stop 1
        end if
          end do
        else
          do i = 1, j
            do jj = 1, n
              do ii = 1, n
                a_plus(ii, jj) = a_orig(ii, jj) + h * ad_orig(idir, ii, jj)
              end do
            end do
            call chetrf(uplo, n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
            if (info_fd /= 0) then
              write (*, *) 'SKIP: CHETRF (+h) failed'
              stop 0
            end if
            do k = 1, n
              if (ipiv_fd(k) <= 0) then
                write (*, *) 'SKIP: CHETRF (+h) produced 2x2 pivots'
                stop 0
              end if
            end do
            call chetri(uplo, n, a_plus, lda, ipiv_fd, work, info_fd)
            if (info_fd /= 0) then
              write (*, *) 'SKIP: CHETRI (+h) failed'
              stop 0
            end if
            y_plus = a_plus

            do jj = 1, n
              do ii = 1, n
                a_minus(ii, jj) = a_orig(ii, jj) - h * ad_orig(idir, ii, jj)
              end do
            end do
            call chetrf(uplo, n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
            if (info_fd /= 0) then
              write (*, *) 'SKIP: CHETRF (-h) failed'
              stop 0
            end if
            do k = 1, n
              if (ipiv_fd(k) <= 0) then
                write (*, *) 'SKIP: CHETRF (-h) produced 2x2 pivots'
                stop 0
              end if
            end do
            call chetri(uplo, n, a_minus, lda, ipiv_fd, work, info_fd)
            if (info_fd /= 0) then
              write (*, *) 'SKIP: CHETRI (-h) failed'
              stop 0
            end if
            y_minus = a_minus

            central_diff_c = (y_plus(i, j) - y_minus(i, j)) / cmplx(2.0e0 * h, 0.0e0)
            rel_err = abs(central_diff_c - ad(idir, i, j)) / max(abs(ad(idir, i, j)), 1.0e-5)
            max_err = max(max_err, rel_err)
            if (rel_err > 2.0e-1) then
              write (*, *) 'FAIL: large rel error (idir,i,j)=', idir, i, j, ' rel_err=', rel_err
              stop 1
            end if
          end do
        end if
      end do
    end do

    write (*, '(1x,a,es12.4)') 'Max relative error (vector dInv): ', max_err
  end do
  write (*, '(1x,a)') 'All tests completed successfully.'
end program test_chetri_dv
