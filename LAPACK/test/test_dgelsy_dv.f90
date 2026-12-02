! Test DGELSY_DV: compare vector-forward tangents against scalar DGELSY_D per direction.
program test_dgelsy_dv
  implicit none

  external :: dgelsy_d, dgelsy_dv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: m = 8, n = 5, nrhs = 2, lda = m, ldb = m, ndir = 3
  integer, parameter :: k = min(m, n)

  integer :: info, idir, i, j, rank
  integer :: iseed(4)
  double precision :: rval(1), rcond

  double precision :: a_orig(lda, n), b_orig(ldb, nrhs)
  double precision :: ad_all(ndir, lda, n), bd_all(ndir, ldb, nrhs)

  ! For DV call
  double precision :: a_dv(lda, n), b_dv(ldb, nrhs)
  double precision :: ad_dv(ndir, lda, n), bd_dv(ndir, ldb, nrhs)
  integer :: jpvt_dv(n)

  ! For scalar _D reference
  double precision :: a_ref(lda, n), b_ref(ldb, nrhs)
  double precision :: ad_ref(lda, n), bd_ref(ldb, nrhs)
  integer :: jpvt_ref(n)

  double precision :: max_err, rel_err, ref_val, dv_val

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DGELSY_DV (vector forward LS)'
  write (*, '(1x,a)') '========================================'

  iseed = (/141, 2931, 2252, 777/)

  do j = 1, n
    do i = 1, m
      call dlarnv(1, iseed, 1, rval)
      a_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
    end do
  end do
  do j = 1, min(m, n)
    a_orig(j, j) = a_orig(j, j) + dble(m)
  end do

  do j = 1, nrhs
    do i = 1, m
      call dlarnv(1, iseed, 1, rval)
      b_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
    end do
  end do

  do idir = 1, ndir
    do j = 1, n
      do i = 1, m
        call dlarnv(1, iseed, 1, rval)
        ad_all(idir, i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
    do j = 1, nrhs
      do i = 1, m
        call dlarnv(1, iseed, 1, rval)
        bd_all(idir, i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do
  end do

  rcond = -1.0d0

  ! Call DGELSY_DV
  a_dv = a_orig
  b_dv = b_orig
  ad_dv = ad_all
  bd_dv = bd_all
  jpvt_dv = 0
  call dgelsy_dv(m, n, nrhs, a_dv, ad_dv, lda, b_dv, bd_dv, ldb, &
                 jpvt_dv, rcond, rank, info, ndir)
  if (info /= 0) then
    write (*, *) 'ERROR: DGELSY_DV returned info = ', info
    stop 1
  end if

  ! Compare each direction against scalar DGELSY_D
  max_err = 0.0d0
  do idir = 1, ndir
    a_ref = a_orig
    b_ref = b_orig
    do j = 1, n
      do i = 1, m
        ad_ref(i, j) = ad_all(idir, i, j)
      end do
    end do
    do j = 1, nrhs
      do i = 1, m
        bd_ref(i, j) = bd_all(idir, i, j)
      end do
    end do

    jpvt_ref = 0
    call dgelsy_d(m, n, nrhs, a_ref, ad_ref, lda, b_ref, bd_ref, ldb, &
                  jpvt_ref, rcond, rank, info)
    if (info /= 0) then
      write (*, *) 'ERROR: DGELSY_D returned info = ', info, ' for dir ', idir
      stop 1
    end if

    ! Check dX
    do j = 1, nrhs
      do i = 1, n
        ref_val = bd_ref(i, j)
        dv_val = bd_dv(idir, i, j)
        if (abs(ref_val) > 1.0d-10) then
          rel_err = abs(dv_val - ref_val) / abs(ref_val)
        else
          rel_err = abs(dv_val - ref_val)
        end if
        max_err = max(max_err, rel_err)
        if (rel_err > 1.0d-12) then
          write (*, *) 'FAIL bd: dir=', idir, ' (i,j)=', i, j, &
                       ' rel_err=', rel_err
          stop 1
        end if
      end do
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (DV vs D): ', max_err
  write (*, '(1x,a)') 'PASS: Vector forward matches scalar forward.'
end program test_dgelsy_dv
