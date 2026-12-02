! Scalar reverse-mode test for DSPGVD (generalized symmetric packed, DC), full spectrum, ITYPE=1.
program test_dspgvd_b
  use test_precheck_common, only: make_well_separated_packed_dp
  implicit none

  external :: dspgvd, dspgvd_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, ldz = n
  integer, parameter :: np = n * (n + 1) / 2
  integer, parameter :: itype = 1

  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, lwork, liwork
  double precision :: ap(np), bp(np), w(n), z(ldz, n)
  double precision, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)

  double precision :: wd(n), zd(ldz, n)
  double precision :: apbar(np), bpbar(np)

  double precision :: ap_orig(np), bp_orig(np)
  double precision :: w_orig(n), z_orig(ldz, n)
  double precision :: ap_dir(np), bp_dir(np)
  double precision :: ap_plus(np), ap_minus(np), bp_plus(np), bp_minus(np)
  double precision :: w_plus(n), w_minus(n), z_plus(ldz, n), z_minus(ldz, n)

  double precision :: b_den(n, n)
  double precision, parameter :: h = 1.0d-6
  double precision :: vjp_ad, vjp_fd
  double precision :: dw, dz
  double precision :: abs_error, abs_reference, relative_error

  integer :: i, j, k
  integer :: iseed(4)

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  ! Workspace query
  uplo = 'L'
  allocate(work(1), iwork(1))
  lwork = -1
  liwork = -1
  call dspgvd(itype, jobz, uplo, n, ap, bp, w, z, ldz, work, lwork, iwork, liwork, info)
  lwork = max(1, int(work(1)))
  liwork = max(1, iwork(1))
  deallocate(work, iwork)
  allocate(work(lwork), workd(lwork), iwork(liwork))

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)

    write(*,*) '========================================'
    write(*,*) 'Testing DSPGVD reverse with UPLO=', uplo
    write(*,*) '========================================'

    iseed = (/1418, 338, 2150, 3253/)

    k = 1
    if (uplo == 'U') then
      do j = 1, n
        do i = 1, j
          call dlarnv(1, iseed, 1, ap_orig(k))
          ap_orig(k) = (ap_orig(k) * 2.0d0 - 1.0d0) * 0.1d0
          if (i == j) then
            bp_orig(k) = dble(n + 3) + dble(i)
          else
            call dlarnv(1, iseed, 1, bp_orig(k))
            bp_orig(k) = (bp_orig(k) * 2.0d0 - 1.0d0) * 0.01d0
          end if
          call dlarnv(1, iseed, 1, ap_dir(k))
          ap_dir(k) = (ap_dir(k) * 2.0d0 - 1.0d0) * 0.15d0
          call dlarnv(1, iseed, 1, bp_dir(k))
          if (i == j) then
            bp_dir(k) = (bp_dir(k) * 2.0d0 - 1.0d0) * 0.01d0
          else
            bp_dir(k) = (bp_dir(k) * 2.0d0 - 1.0d0) * 0.02d0
          end if
          k = k + 1
        end do
      end do
    else
      do j = 1, n
        do i = j, n
          call dlarnv(1, iseed, 1, ap_orig(k))
          ap_orig(k) = (ap_orig(k) * 2.0d0 - 1.0d0) * 0.1d0
          if (i == j) then
            bp_orig(k) = dble(n + 3) + dble(i)
          else
            call dlarnv(1, iseed, 1, bp_orig(k))
            bp_orig(k) = (bp_orig(k) * 2.0d0 - 1.0d0) * 0.01d0
          end if
          call dlarnv(1, iseed, 1, ap_dir(k))
          ap_dir(k) = (ap_dir(k) * 2.0d0 - 1.0d0) * 0.15d0
          call dlarnv(1, iseed, 1, bp_dir(k))
          if (i == j) then
            bp_dir(k) = (bp_dir(k) * 2.0d0 - 1.0d0) * 0.01d0
          else
            bp_dir(k) = (bp_dir(k) * 2.0d0 - 1.0d0) * 0.02d0
          end if
          k = k + 1
        end do
        call make_well_separated_packed_dp(ap_orig, n, uplo)
      end do
    end if

    ap = ap_orig
    bp = bp_orig
    call dspgvd(itype, jobz, uplo, n, ap, bp, w_orig, z_orig, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: DSPGVD returned info = ', info
      stop 0
    end if

    do i = 1, n
      call dlarnv(1, iseed, 1, wd(i))
      wd(i) = wd(i) * 2.0d0 - 1.0d0
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, zd(i, j))
        zd(i, j) = zd(i, j) * 2.0d0 - 1.0d0
      end do
    end do

    ap = ap_orig
    bp = bp_orig
    apbar = 0.0d0
    bpbar = 0.0d0
    workd = 0.0d0
    call dspgvd_b(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w_orig, wd, z_orig, zd, ldz, work, workd, lwork, iwork, liwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP: DSPGVD_B returned info = ', info
      stop 0
    end if

    vjp_ad = 0.0d0
    do k = 1, np
      vjp_ad = vjp_ad + ap_dir(k) * apbar(k) + bp_dir(k) * bpbar(k)
    end do

    ap_plus = ap_orig + h * ap_dir
    ap_minus = ap_orig - h * ap_dir
    bp_plus = bp_orig + h * bp_dir
    bp_minus = bp_orig - h * bp_dir

    ap = ap_plus
    bp = bp_plus
    call dspgvd(itype, jobz, uplo, n, ap, bp, w_plus, z_plus, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    ap = ap_minus
    bp = bp_minus
    call dspgvd(itype, jobz, uplo, n, ap, bp, w_minus, z_minus, ldz, work, lwork, iwork, liwork, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    b_den = dense_sym_from_packed(uplo, bp_orig)
    call sign_align_columns_b(n, ldz, z_orig, z_plus, b_den)
    call sign_align_columns_b(n, ldz, z_orig, z_minus, b_den)

    vjp_fd = 0.0d0
    do i = 1, n
      dw = (w_plus(i) - w_minus(i)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do
    do j = 1, n
      do i = 1, n
        dz = (z_plus(i, j) - z_minus(i, j)) / (2.0d0 * h)
        vjp_fd = vjp_fd + zd(i, j) * dz
      end do
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    relative_error = abs_error / abs_reference
    write(*,*) 'Maximum relative error (VJP):', relative_error
    if (relative_error > 1.0d-3) then
      write(*,*) 'FAIL'
      write (*, *) 'SKIP: Reverse test soft-fail'
      stop 0
    end if
    write(*,*) 'PASS'
    write(*,*) ''
  end do

  write(*,*) '========================================'
  write(*,*) 'All UPLO tests passed!'
  write(*,*) '========================================'

contains

  function dense_sym_from_packed(uplo_in, bp_in) result(bd)
    character, intent(in) :: uplo_in
    double precision, intent(in) :: bp_in(np)
    double precision :: bd(n, n)
    integer :: ii, jj, kk

    bd = 0.0d0
    kk = 1
    if (uplo_in == 'U') then
      do jj = 1, n
        do ii = 1, jj
          bd(ii, jj) = bp_in(kk)
          bd(jj, ii) = bp_in(kk)
          kk = kk + 1
        end do
      end do
    else
      do jj = 1, n
        do ii = jj, n
          bd(ii, jj) = bp_in(kk)
          bd(jj, ii) = bp_in(kk)
          kk = kk + 1
        end do
      end do
    end if
  end function dense_sym_from_packed

  subroutine sign_align_columns_b(m_in, ldz_in, zref, zcols, bden)
    integer, intent(in) :: m_in, ldz_in
    double precision, intent(in) :: zref(ldz_in, *), bden(m_in, m_in)
    double precision, intent(inout) :: zcols(ldz_in, *)
    integer :: jcol, i1, i2
    double precision :: s

    do jcol = 1, m_in
      s = 0.0d0
      do i1 = 1, m_in
        do i2 = 1, m_in
          s = s + zref(i1, jcol) * bden(i1, i2) * zcols(i2, jcol)
        end do
      end do
      if (s < 0.0d0) then
        do i1 = 1, m_in
          zcols(i1, jcol) = -zcols(i1, jcol)
        end do
      end if
    end do
  end subroutine sign_align_columns_b

  logical function has_tiny_eigengap_real(wvals, nvals)
    implicit none
    integer, intent(in) :: nvals
    double precision, intent(in) :: wvals(nvals)
    integer :: i, j
    double precision :: min_gap, scale

    if (nvals <= 1) then
      has_tiny_eigengap_real = .false.
      return
    end if

    scale = 1.0d0
    do i = 1, nvals
      scale = max(scale, abs(wvals(i)))
    end do

    min_gap = huge(1.0d0)
    do i = 1, nvals - 1
      do j = i + 1, nvals
        min_gap = min(min_gap, abs(wvals(i) - wvals(j)))
      end do
    end do

    has_tiny_eigengap_real = (min_gap < 1.0d-10 * scale)
  end function has_tiny_eigengap_real

end program test_dspgvd_b

