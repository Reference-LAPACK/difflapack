! Vector forward test: ZHETRI_DV vs central FD.
program test_zhetri_dv
  use lapack_linear_test_helpers, only: lapack_strict_check_zhetri
  implicit none

  integer, parameter :: n = 5, lda = n, ndir = 2
  integer, parameter :: lwork = max(1, 128*n)
  double precision, parameter :: h = 1.0d-6
  character(len=1) :: uplo
  integer :: iup

  integer, parameter :: strict_mat_max_try = 128
  integer :: strict_try
  logical :: strict_ok

  integer :: info, info_fd, i, j, k, idir, ii, jj
  integer :: ipiv(n), ipiv_fd(n), iseed(4)
  double precision :: rr(1), ri(1)
  ! Tapenade-style vector layout: leading dimension is direction
  COMPLEX*16 :: a(lda, n), ad(ndir, lda, n)
  COMPLEX*16 :: a_orig(lda, n), ad_orig(ndir, lda, n)
  COMPLEX*16 :: a_plus(lda, n), a_minus(lda, n)
  COMPLEX*16 :: y_plus(lda, n), y_minus(lda, n)
  COMPLEX*16 :: work(lwork)
  double precision :: rel_err, max_err
  complex*16 :: central_diff_c

  external :: zhetrf, zhetrf_dv, zhetri, ZHETRI_DV
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing ZHETRI_DV (vector forward)'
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
      iseed = (/135, MOD(51+(42 + strict_try - 1)*7, 4096), MOD(2433+(42 + strict_try - 1)*13, 4096), 2*MOD(1819+(42 + strict_try - 1)*19, 2048)+1/)

    do j = 1, n
      do i = j + 1, n
        call dlarnv(1, iseed, 1, rr)
        call dlarnv(1, iseed, 1, ri)
        a_orig(i, j) = cmplx((rr(1)*2.0d0 - 1.0d0) * 0.25d0, (ri(1)*2.0d0 - 1.0d0) * 0.25d0, 8)
        a_orig(j, i) = DCONJG(a_orig(i, j))
      end do
      if (mod(j, 2) == 0) then
        a_orig(j, j) = -3.0d0*dble(n)
      else
        a_orig(j, j) = 3.0d0*dble(n)
      end if
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, j
          call dlarnv(1, iseed, 1, rr)
          call dlarnv(1, iseed, 1, ri)
          ad_orig(idir, i, j) = cmplx(rr(1) * 2.0d0 - 1.0d0, ri(1) * 2.0d0 - 1.0d0, 8)
        end do
      end do
      do j = 1, n
        do i = j + 1, n
          ad_orig(idir, i, j) = ad_orig(idir, j, i)
        end do
      end do
    end do

      strict_ok = lapack_strict_check_zhetri(uplo, n, a_orig, lda)
      if (strict_ok) exit
    end do
    if (.not. strict_ok) then
      write (*, *) 'FAIL: strict matrix check (ZHETRI) exhausted tries, UPLO =', uplo
      stop 1
    end if

    a = a_orig
    ad = ad_orig
    call zhetrf_dv(uplo, n, a, ad, lda, ipiv, work, lwork, info, ndir)
    if (info /= 0) then
      write (*, *) 'SKIP: ZHETRF_DV failed'
      stop 0
    end if
    do k = 1, n
      if (ipiv(k) <= 0) then
        write (*, *) 'SKIP: ZHETRF_DV produced 2x2 pivots'
        stop 0
      end if
    end do

    call ZHETRI_DV(uplo, n, a, ad, lda, ipiv, work, info, ndir)
    if (info /= 0) then
      write (*, *) 'ERROR: ZHETRI_DV returned info = ', info
      stop 1
    end if

    max_err = 0.0d0
    do idir = 1, ndir
      do j = 1, n
        if (uplo == 'L' .or. uplo == 'l') then
          do i = j, n
        do jj = 1, n
          do ii = 1, n
            a_plus(ii, jj) = a_orig(ii, jj) + h * ad_orig(idir, ii, jj)
          end do
        end do
        call zhetrf(uplo, n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: ZHETRF (+h) failed'
          stop 0
        end if
        do k = 1, n
          if (ipiv_fd(k) <= 0) then
            write (*, *) 'SKIP: ZHETRF (+h) produced 2x2 pivots'
            stop 0
          end if
        end do
        call zhetri(uplo, n, a_plus, lda, ipiv_fd, work, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: ZHETRI (+h) failed'
          stop 0
        end if
        y_plus = a_plus

        do jj = 1, n
          do ii = 1, n
            a_minus(ii, jj) = a_orig(ii, jj) - h * ad_orig(idir, ii, jj)
          end do
        end do
        call zhetrf(uplo, n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: ZHETRF (-h) failed'
          stop 0
        end if
        do k = 1, n
          if (ipiv_fd(k) <= 0) then
            write (*, *) 'SKIP: ZHETRF (-h) produced 2x2 pivots'
            stop 0
          end if
        end do
        call zhetri(uplo, n, a_minus, lda, ipiv_fd, work, info_fd)
        if (info_fd /= 0) then
          write (*, *) 'SKIP: ZHETRI (-h) failed'
          stop 0
        end if
        y_minus = a_minus

        central_diff_c = (y_plus(i, j) - y_minus(i, j)) / cmplx(2.0d0 * h, 0.0d0, 8)
        rel_err = abs(central_diff_c - ad(idir, i, j)) / max(abs(ad(idir, i, j)), 1.0d-10)
        max_err = max(max_err, rel_err)
        if (rel_err > 5.0d-3) then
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
            call zhetrf(uplo, n, a_plus, lda, ipiv_fd, work, lwork, info_fd)
            if (info_fd /= 0) then
              write (*, *) 'SKIP: ZHETRF (+h) failed'
              stop 0
            end if
            do k = 1, n
              if (ipiv_fd(k) <= 0) then
                write (*, *) 'SKIP: ZHETRF (+h) produced 2x2 pivots'
                stop 0
              end if
            end do
            call zhetri(uplo, n, a_plus, lda, ipiv_fd, work, info_fd)
            if (info_fd /= 0) then
              write (*, *) 'SKIP: ZHETRI (+h) failed'
              stop 0
            end if
            y_plus = a_plus

            do jj = 1, n
              do ii = 1, n
                a_minus(ii, jj) = a_orig(ii, jj) - h * ad_orig(idir, ii, jj)
              end do
            end do
            call zhetrf(uplo, n, a_minus, lda, ipiv_fd, work, lwork, info_fd)
            if (info_fd /= 0) then
              write (*, *) 'SKIP: ZHETRF (-h) failed'
              stop 0
            end if
            do k = 1, n
              if (ipiv_fd(k) <= 0) then
                write (*, *) 'SKIP: ZHETRF (-h) produced 2x2 pivots'
                stop 0
              end if
            end do
            call zhetri(uplo, n, a_minus, lda, ipiv_fd, work, info_fd)
            if (info_fd /= 0) then
              write (*, *) 'SKIP: ZHETRI (-h) failed'
              stop 0
            end if
            y_minus = a_minus

            central_diff_c = (y_plus(i, j) - y_minus(i, j)) / cmplx(2.0d0 * h, 0.0d0, 8)
            rel_err = abs(central_diff_c - ad(idir, i, j)) / max(abs(ad(idir, i, j)), 1.0d-10)
            max_err = max(max_err, rel_err)
            if (rel_err > 5.0d-3) then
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
end program test_zhetri_dv
