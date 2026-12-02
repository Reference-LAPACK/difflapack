! Test CGELSS_BV: compare vector-reverse adjoints against scalar CGELSS_B per direction.
program test_cgelss_bv
  implicit none

  external :: cgelss_b, cgelss_bv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: m = 8, n = 5, nrhs = 2, lda = m, ldb = m, ndir = 3
  integer, parameter :: k = min(m, n)

  integer :: info, idir, i, j, rank
  integer :: iseed(4)
  real :: rval(1), rcond

  complex :: a_orig(lda, n), b_orig(ldb, nrhs)
  complex :: xbar_all(ndir, n, nrhs), sbar_all(ndir, k)

  ! For BV call
  complex :: a_bv(lda, n), b_bv(ldb, nrhs)
  complex :: adb_bv(ndir, lda, n), bdb_bv(ndir, ldb, nrhs)
  real :: s_bv(k), sbar_bv(ndir, k)

  ! For scalar _B reference
  complex :: a_ref(lda, n), b_ref(ldb, nrhs)
  complex :: adb_ref(lda, n), bdb_ref(ldb, nrhs)
  real :: s_ref(k), sbar_ref(k)

  real :: max_err, rel_err, ref_val, bv_val

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing CGELSS_BV (vector reverse LS)'
  write (*, '(1x,a)') '========================================'

  iseed = (/1264, 3107, 219, 631/)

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

  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        xbar_all(idir, i, j) = rval(1) * 2.0e0 - 1.0e0
      end do
    end do
    do i = 1, k
      call slarnv(1, iseed, 1, rval)
      sbar_all(idir, i) = rval(1) * 2.0e0 - 1.0e0
    end do
  end do

  rcond = -1.0e0

  ! Call CGELSS_BV
  a_bv = a_orig
  b_bv = b_orig
  do idir = 1, ndir
    do j = 1, nrhs
      do i = 1, n
        bdb_bv(idir, i, j) = xbar_all(idir, i, j)
      end do
      do i = n + 1, m
        bdb_bv(idir, i, j) = 0.0e0
      end do
    end do
    do i = 1, k
      sbar_bv(idir, i) = sbar_all(idir, i)
    end do
  end do
  call cgelss_bv(m, n, nrhs, a_bv, adb_bv, lda, b_bv, bdb_bv, ldb, &
                 s_bv, sbar_bv, rcond, rank, info, ndir)
  if (info /= 0) then
    write (*, *) 'ERROR: CGELSS_BV returned info = ', info
    stop 1
  end if

  ! Compare each direction against scalar CGELSS_B
  max_err = 0.0e0
  do idir = 1, ndir
    a_ref = a_orig
    b_ref = b_orig
    do j = 1, nrhs
      do i = 1, n
        bdb_ref(i, j) = xbar_all(idir, i, j)
      end do
      do i = n + 1, m
        bdb_ref(i, j) = 0.0e0
      end do
    end do
    do i = 1, k
      sbar_ref(i) = sbar_all(idir, i)
    end do

    call cgelss_b(m, n, nrhs, a_ref, adb_ref, lda, b_ref, bdb_ref, ldb, &
                  s_ref, sbar_ref, rcond, rank, info)
    if (info /= 0) then
      write (*, *) 'ERROR: CGELSS_B returned info = ', info, ' for dir ', idir
      stop 1
    end if

    ! Check A_bar
    do j = 1, n
      do i = 1, m
        ref_val = adb_ref(i, j)
        bv_val = adb_bv(idir, i, j)
        if (abs(ref_val) > 1.0e-10) then
          rel_err = abs(bv_val - ref_val) / abs(ref_val)
        else
          rel_err = abs(bv_val - ref_val)
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 1.0e-12) then
          write (*, *) 'FAIL adb: dir=', idir, ' (i,j)=', i, j, &
                       ' rel_err=', rel_err
          stop 1
        end if
      end do
    end do

    ! Check B_bar
    do j = 1, nrhs
      do i = 1, m
        ref_val = bdb_ref(i, j)
        bv_val = bdb_bv(idir, i, j)
        if (abs(ref_val) > 1.0e-10) then
          rel_err = abs(bv_val - ref_val) / abs(ref_val)
        else
          rel_err = abs(bv_val - ref_val)
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 1.0e-12) then
          write (*, *) 'FAIL bdb: dir=', idir, ' (i,j)=', i, j, &
                       ' rel_err=', rel_err
          stop 1
        end if
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (BV vs B): ', max_err
  write (*, '(1x,a)') 'PASS: Vector reverse matches scalar reverse.'
end program test_cgelss_bv
