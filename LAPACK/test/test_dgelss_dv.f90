! Test DGELSS_DV: compare vector-forward tangents against scalar DGELSS_D per direction.
program test_dgelss_dv
  implicit none

  external :: dgelss_d, dgelss_dv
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
  double precision :: s_dv(k), sd_dv(ndir, k)

  ! For scalar _D reference
  double precision :: a_ref(lda, n), b_ref(ldb, nrhs)
  double precision :: ad_ref(lda, n), bd_ref(ldb, nrhs)
  double precision :: s_ref(k), sd_ref(k)

  double precision :: max_err, rel_err, ref_val, dv_val

  write (*, '(1x,a)') '========================================'
  write (*, '(1x,a)') 'Testing DGELSS_DV (vector forward LS)'
  write (*, '(1x,a)') '========================================'

  iseed = (/1944, 896, 3136, 3557/)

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

  ! Call DGELSS_DV
  a_dv = a_orig
  b_dv = b_orig
  ad_dv = ad_all
  bd_dv = bd_all
  call dgelss_dv(m, n, nrhs, a_dv, ad_dv, lda, b_dv, bd_dv, ldb, &
                 s_dv, sd_dv, rcond, rank, info, ndir)
  if (info /= 0) then
    write (*, *) 'ERROR: DGELSS_DV returned info = ', info
    stop 1
  end if

  ! Compare each direction against scalar DGELSS_D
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

    call dgelss_d(m, n, nrhs, a_ref, ad_ref, lda, b_ref, bd_ref, ldb, &
                  s_ref, sd_ref, rcond, rank, info)
    if (info /= 0) then
      write (*, *) 'ERROR: DGELSS_D returned info = ', info, ' for dir ', idir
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

    ! Check dS
    do i = 1, k
      ref_val = sd_ref(i)
      dv_val = sd_dv(idir, i)
      if (abs(ref_val) > 1.0d-10) then
        rel_err = abs(dv_val - ref_val) / abs(ref_val)
      else
        rel_err = abs(dv_val - ref_val)
      end if
      max_err = max(max_err, rel_err)
      if (rel_err > 1.0d-12) then
        write (*, *) 'FAIL sd: dir=', idir, ' i=', i, &
                     ' rel_err=', rel_err
        stop 1
      end if
    end do
  end do

  write (*, '(1x,a,es12.4)') 'Max relative error (DV vs D): ', max_err
  write (*, '(1x,a)') 'PASS: Vector forward matches scalar forward.'
end program test_dgelss_dv
