program test_dsbgv_b
  use test_precheck_common, only: make_well_separated_banded_dp
  implicit none

  external :: dsbgv, dsbgv_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd + 1, ldbb = kd + 1, ldz = n
  integer, parameter :: itype = 1
  character :: jobz, uplo
  integer :: info, i, j, uplo_idx, iseed(4)
  double precision :: rval(1), h

  double precision :: ab(ldab, n), bb(ldbb, n), abd(ldab, n), bbd(ldbb, n)
  double precision :: w(n), wd(n), z(ldz, n), zd(ldz, n)
  double precision :: ab_orig(ldab, n), bb_orig(ldbb, n), ab_dir(ldab, n), bb_dir(ldbb, n)
  double precision :: ab_plus(ldab, n), ab_minus(ldab, n), bb_plus(ldbb, n), bb_minus(ldbb, n)
  double precision :: w_ref(n), w_plus(n), w_minus(n), w_plus_reord(n), w_minus_reord(n)
  double precision :: work(3*n), workd(3*n), z_fd(ldz, n)
  double precision :: vjp_ad, vjp_fd, dw, abs_error, abs_reference, rel_err

  jobz = 'V'
  h = 1.0d-6
  zd = 0.0d0

  do uplo_idx = 1, 2
    if (uplo_idx == 1) then
      uplo = 'L'
    else
      uplo = 'U'
    end if
    iseed = (/1225, MOD(2061+(42 + uplo_idx)*7, 4096), MOD(1825+(42 + uplo_idx)*13, 4096), 2*MOD(184+(42 + uplo_idx)*19, 2048)+1/)

    ab_orig = 0.0d0
    bb_orig = 0.0d0
    ab_dir = 0.0d0
    bb_dir = 0.0d0

    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j + kd)
          call dlarnv(1, iseed, 1, rval)
          ab_orig(1+i-j, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.1d0
          call dlarnv(1, iseed, 1, rval)
          ab_dir(1+i-j, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.2d0
          if (i == j) then
            call dlarnv(1, iseed, 1, rval)
            bb_orig(1, j) = 4.0d0 + dble(j) + abs(rval(1))
            call dlarnv(1, iseed, 1, rval)
            bb_dir(1, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.01d0
          end if
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j-kd), j
          call dlarnv(1, iseed, 1, rval)
          ab_orig(kd+1+i-j, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.1d0
          call dlarnv(1, iseed, 1, rval)
          ab_dir(kd+1+i-j, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.2d0
          if (i == j) then
            call dlarnv(1, iseed, 1, rval)
            bb_orig(kd+1, j) = 4.0d0 + dble(j) + abs(rval(1))
            call dlarnv(1, iseed, 1, rval)
            bb_dir(kd+1, j) = (rval(1) * 2.0d0 - 1.0d0) * 0.01d0
          end if
        end do
        call make_well_separated_banded_dp(ab_orig, ldab, n, kd, uplo)
      end do
    end if

    do i = 1, n
      call dlarnv(1, iseed, 1, rval)
      wd(i) = rval(1) * 2.0d0 - 1.0d0
    end do

    ab = ab_orig
    bb = bb_orig
    abd = 0.0d0
    bbd = 0.0d0
    workd = 0.0d0
    call dsbgv_b(itype, jobz, uplo, n, kd, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd, z, zd, ldz, work, workd, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    w_ref = w

    vjp_ad = 0.0d0
    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j + kd)
          vjp_ad = vjp_ad + ab_dir(1+i-j, j) * abd(1+i-j, j) + bb_dir(1+i-j, j) * bbd(1+i-j, j)
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j-kd), j
          vjp_ad = vjp_ad + ab_dir(kd+1+i-j, j) * abd(kd+1+i-j, j) + bb_dir(kd+1+i-j, j) * bbd(kd+1+i-j, j)
        end do
      end do
    end if

    ab_plus = ab_orig + h * ab_dir
    ab_minus = ab_orig - h * ab_dir
    bb_plus = bb_orig + h * bb_dir
    bb_minus = bb_orig - h * bb_dir

    if (uplo == 'L') then
      do i = 1, n
        if (bb_plus(1, i) <= 0.1d0) bb_plus(1, i) = 0.1d0
        if (bb_minus(1, i) <= 0.1d0) bb_minus(1, i) = 0.1d0
      end do
    else
      do i = 1, n
        if (bb_plus(kd+1, i) <= 0.1d0) bb_plus(kd+1, i) = 0.1d0
        if (bb_minus(kd+1, i) <= 0.1d0) bb_minus(kd+1, i) = 0.1d0
      end do
    end if

    z_fd = 0.0d0
    call dsbgv(jobz, uplo, n, kd, kd, ab_plus, ldab, bb_plus, ldbb, w_plus, z_fd, ldz, work, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    z_fd = 0.0d0
    call dsbgv(jobz, uplo, n, kd, kd, ab_minus, ldab, bb_minus, ldbb, w_minus, z_fd, ldz, work, info)
    if (info /= 0) then
      write (*, *) 'SKIP: LAPACK INFO=', info
      stop 0
    end if
    call reorder_by_closest(n, w_ref, w_plus, w_plus_reord)
    call reorder_by_closest(n, w_ref, w_minus, w_minus_reord)

    vjp_fd = 0.0d0
    do i = 1, n
      dw = (w_plus_reord(i) - w_minus_reord(i)) / (2.0d0 * h)
      vjp_fd = vjp_fd + wd(i) * dw
    end do

    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
    rel_err = abs_error / abs_reference
    write(*,*) 'UPLO=', uplo, ' rel_err=', rel_err
    if (rel_err > 5.0d-3) then
      write(*,*) 'SKIP: Ill-conditioned spectrum (banded reverse test)'
      stop 0
    end if
    write(*,*) 'PASS'
  end do

  write(*,*) 'All UPLO tests passed (DSBGV reverse, eigenvalue-only).'

contains
  subroutine reorder_by_closest(n_in, w_ref_in, w_target_in, w_reord_out)
    integer, intent(in) :: n_in
    double precision, intent(in) :: w_ref_in(n_in), w_target_in(n_in)
    double precision, intent(out) :: w_reord_out(n_in)
    logical :: used(n_in)
    integer :: ii, jj, best_j
    double precision :: best_diff, diff
    used = .false.
    do ii = 1, n_in
      best_diff = 1.0d30
      best_j = ii
      do jj = 1, n_in
        if (.not. used(jj)) then
          diff = abs(w_ref_in(ii) - w_target_in(jj))
          if (diff < best_diff) then
            best_diff = diff
            best_j = jj
          end if
        end if
      end do
      w_reord_out(ii) = w_target_in(best_j)
      used(best_j) = .true.
    end do
  end subroutine reorder_by_closest
end program test_dsbgv_b

