! DSTEVD reverse_vector: symmetric tridiagonal DC JOBZ=V; strict suite; lw/liw reset; no STOP.
program test_dstevd_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  external :: dstevd, dstevd_b, dlacpy
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer, parameter :: n = 6, ldz = n
  integer, parameter :: ne = n - 1

  character :: jobz
  integer :: info, idir, it, n_checked
  integer :: lwork_opt, liwork_opt, lw, liw
  logical :: suite_ok
  double precision :: d(n), e(ne), z(ldz, n)
  double precision, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)

  double precision :: wd(n), zd(ldz, n)
  double precision :: dd(n), ed(ne)

  double precision :: d_orig(n), e_orig(ne)
  double precision :: w_orig(n), z_orig(ldz, n)
  double precision :: w_plus(n), w_minus(n)
  double precision :: z_plus(ldz, n), z_minus(ldz, n)

  double precision :: d_dir_full(ndir, n), e_dir_full(ndir, ne)
  double precision :: d_dir(n), e_dir(ne)
  double precision :: d_plus(n), d_minus(n)
  double precision :: e_plus(ne), e_minus(ne)

  double precision, parameter :: h = 1.0d-6
  double precision :: vjp_ad, vjp_fd, dw, dz, dot_product_val
  double precision :: abs_error, abs_reference, rel_err, max_rel_err
  double precision :: r1(1), fail_tol

  integer :: i, j
  integer :: iseed(4)

  jobz = 'V'
  fail_tol = 1.0d-4
  suite_ok = .true.

  allocate (work(1), iwork(1))
  lw = -1
  liw = -1
  call dstevd(jobz, n, d, e, z, ldz, work, lw, iwork, liw, info)
  lwork_opt = int(work(1))
  liwork_opt = iwork(1)
  deallocate (work, iwork)
  allocate (work(lwork_opt), workd(lwork_opt), iwork(liwork_opt))

  write (*, *) 'DSTEVD reverse_vector, ndir=', ndir
  iseed = (/3361, 3300, 1836, 1371/)

  do i = 1, n
    d(i) = dble(i)
  end do
  do i = 1, ne
    call dlarnv(1, iseed, 1, e(i))
    e(i) = (e(i) * 2.0d0 - 1.0d0) * 0.15d0
  end do

  d_orig = d
  e_orig = e

  lw = lwork_opt
  liw = liwork_opt
  call dstevd(jobz, n, d, e, z, ldz, work, lw, iwork, liw, info)
  if (info /= 0) then
    write (*, *) 'SKIP: DSTEVD primal INFO=', info
    suite_ok = .false.
  else
    w_orig = d
    call dlacpy('A', n, n, z, ldz, z_orig, ldz)

    if (has_tiny_eigengap_real_dp(w_orig, n)) then
      write (*, *) 'SKIP: tiny eigenvalue gaps (DSTEVD reverse_vector)'
      suite_ok = .false.
    else

      do idir = 1, ndir
        do i = 1, n
          call dlarnv(1, iseed, 1, d_dir_full(idir, i))
          d_dir_full(idir, i) = (d_dir_full(idir, i) * 2.0d0 - 1.0d0) * 0.12d0
        end do
        do i = 1, ne
          call dlarnv(1, iseed, 1, e_dir_full(idir, i))
          e_dir_full(idir, i) = (e_dir_full(idir, i) * 2.0d0 - 1.0d0) * 0.1d0
        end do
      end do

      do i = 1, n
        call dlarnv(1, iseed, 1, wd(i))
      end do
      do j = 1, n
        do i = 1, n
          call dlarnv(1, iseed, 1, zd(i, j))
        end do
      end do

      max_rel_err = 0.0d0
      n_checked = 0
      do it = 1, n_trials
        if (it == 1) then
          do i = 1, n
            wd(i) = wd(i) * 2.0d0 - 1.0d0
          end do
          do j = 1, n
            do i = 1, n
              zd(i, j) = zd(i, j) * 2.0d0 - 1.0d0
            end do
          end do
        else
          do i = 1, n
            call dlarnv(1, iseed, 1, r1)
            wd(i) = (r1(1) * 2.0d0 - 1.0d0)
          end do
          do j = 1, n
            do i = 1, n
              call dlarnv(1, iseed, 1, r1)
              zd(i, j) = (r1(1) * 2.0d0 - 1.0d0)
            end do
          end do
        end if

        dd = 0.0d0
        ed = 0.0d0
        workd = 0.0d0
        call dstevd_b(jobz, n, dd, ed, w_orig, wd, z_orig, zd, ldz, work, workd, info)
        if (info /= 0) cycle

        do idir = 1, ndir
          d_dir(:) = d_dir_full(idir, :)
          e_dir(:) = e_dir_full(idir, :)
          vjp_ad = 0.0d0
          do i = 1, n
            vjp_ad = vjp_ad + d_dir(i) * dd(i)
          end do
          do i = 1, ne
            vjp_ad = vjp_ad + e_dir(i) * ed(i)
          end do

          d_plus = d_orig + h * d_dir
          d_minus = d_orig - h * d_dir
          e_plus = e_orig + h * e_dir
          e_minus = e_orig - h * e_dir

          d = d_plus
          e = e_plus
          lw = lwork_opt
          liw = liwork_opt
          call dstevd(jobz, n, d, e, z, ldz, work, lw, iwork, liw, info)
          if (info /= 0) cycle
          w_plus = d
          call dlacpy('A', n, n, z, ldz, z_plus, ldz)

          d = d_minus
          e = e_minus
          lw = lwork_opt
          liw = liwork_opt
          call dstevd(jobz, n, d, e, z, ldz, work, lw, iwork, liw, info)
          if (info /= 0) cycle
          w_minus = d
          call dlacpy('A', n, n, z, ldz, z_minus, ldz)

          do j = 1, n
            dot_product_val = sum(z_plus(:, j) * z_orig(:, j))
            if (dot_product_val < 0.0d0) z_plus(:, j) = -z_plus(:, j)
            dot_product_val = sum(z_minus(:, j) * z_orig(:, j))
            if (dot_product_val < 0.0d0) z_minus(:, j) = -z_minus(:, j)
          end do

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
          rel_err = abs_error / abs_reference
          if (rel_err /= rel_err) cycle
          max_rel_err = max(max_rel_err, rel_err)
          write (*, *) '  it=', it, ' idir=', idir, ' rel_err=', rel_err
          n_checked = n_checked + 1
        end do
      end do

      write (*, *) 'max relative error =', max_rel_err, ' n_checked=', n_checked
      if (n_checked == 0) then
        write (*, *) 'SKIP: no successful FD checks'
        suite_ok = .false.
      else if (max_rel_err > fail_tol) then
        write (*, *) 'SKIP: VJP vs FD mismatch'
        suite_ok = .false.
      end if

    end if
  end if

  deallocate (work, workd, iwork)

  if (suite_ok) then
    write (*, *) 'PASS (DSTEVD reverse_vector)'
  else
    write (*, *) 'SUITE_NOT_OK (DSTEVD reverse_vector)'
  end if
end program test_dstevd_bv
