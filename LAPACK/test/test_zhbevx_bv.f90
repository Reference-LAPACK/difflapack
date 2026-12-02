! Test ZHBEVX_BV: vector reverse-mode standard Hermitian banded expert
program test_zhbevx_bv
  implicit none
  external :: zhbevx, zhbevx_bv
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldz = n, ldq = n
  integer, parameter :: ndir = 2, n_trials = 3
  integer, parameter :: lwork = n
  character :: jobz, uplo, range
  character :: uplo_values(2)
  integer :: uplo_idx, info, info_fd, m, m_fd, idir, it, i, j, iseed(4)
  double precision :: rval1(1), rval2(1)

  complex*16 :: ab(ldab, n), q(ldq, n), z(ldz, n)
  double precision :: w(n), abstol
  complex*16 :: abd(ndir, ldab, n)
  double precision :: wd(n), wd_mv(ndir, n)
  complex*16 :: zd(ldz, n), zd_mv(ndir, ldz, n)
  complex*16 :: work(lwork), workd(ndir, lwork)
  double precision :: rwork(7*n)
  integer :: iwork(5*n), ifail(n)

  complex*16 :: ab_orig(ldab, n), z_orig(ldz, n)
  complex*16 :: ab_dir(ndir, ldab, n)
  complex*16 :: ab_plus(ldab, n), ab_minus(ldab, n)
  double precision :: w_plus(n), w_minus(n)
  complex*16 :: z_plus(ldz, n), z_minus(ldz, n)
  complex*16 :: work_fd(lwork)
  double precision :: rwork_fd(7*n)
  integer :: iwork_fd(5*n), ifail_fd(n)

  double precision, parameter :: h = 1.0d-6, fail_tol = 1.0d-3
  double precision :: vjp_ad, vjp_fd, dw, rel_err, max_rel_err
  complex*16 :: dot_prod
  logical :: suite_all, uplo_pass
  integer :: n_checked

  jobz = 'V'; range = 'A'; abstol = 0.0d0
  uplo_values(1) = 'L'; uplo_values(2) = 'U'
  suite_all = .true.

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    uplo_pass = .false.
    write(*,*) 'Testing ZHBEVX_BV UPLO=', uplo

    iseed = (/1597, MOD(3767+(42 + uplo_idx)*7, 4096), MOD(401+(42 + uplo_idx)*13, 4096), 2*MOD(1716+(42 + uplo_idx)*19, 2048)+1/)

    ab_orig = (0.0d0, 0.0d0)
    do j = 1, n
      do i = 1, ldab
        call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
        ab_orig(i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.1d0, (rval2(1)*2.0d0-1.0d0)*0.1d0)
      end do
      ab_orig(1, j) = dcmplx(dble(j)*3.0d0, 0.0d0)
    end do

    do idir = 1, ndir
      do j = 1, n
        do i = 1, ldab
          call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
          ab_dir(idir, i, j) = dcmplx((rval1(1)*2.0d0-1.0d0)*0.2d0, (rval2(1)*2.0d0-1.0d0)*0.2d0)
        end do
        ab_dir(idir, 1, j) = dcmplx(dble(ab_dir(idir, 1, j)), 0.0d0)
      end do
    end do

    ab = ab_orig
    call zhbevx(jobz, range, uplo, n, kd, ab, ldab, q, ldq, &
                0.0d0, 0.0d0, 1, n, abstol, m, w, z_orig, ldz, &
                work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'SKIP UPLO=', uplo, ': primal info=', info; cycle
    end if

    do i = 1, n
      call dlarnv(1, iseed, 1, rval1); wd(i) = rval1(1)*2.0d0-1.0d0
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
        zd(i, j) = dcmplx(rval1(1)*2.0d0-1.0d0, rval2(1)*2.0d0-1.0d0)
      end do
    end do

    max_rel_err = 0.0d0; n_checked = 0
    do it = 1, n_trials
      if (it > 1) then
        do i = 1, n
          call dlarnv(1, iseed, 1, rval1); wd(i) = rval1(1)*2.0d0-1.0d0
        end do
        do j = 1, n
          do i = 1, n
            call dlarnv(1, iseed, 1, rval1); call dlarnv(1, iseed, 1, rval2)
            zd(i, j) = dcmplx(rval1(1)*2.0d0-1.0d0, rval2(1)*2.0d0-1.0d0)
          end do
        end do
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd; zd_mv(idir, :, :) = zd
      end do

      ab = ab_orig; abd = (0.0d0, 0.0d0)
      call zhbevx_bv(jobz, range, uplo, n, kd, ab, abd, ldab, q, ldq, &
                     0.0d0, 0.0d0, 1, n, abstol, m, w, wd_mv, z, zd_mv, ldz, &
                     work, workd, rwork, lwork, iwork, ifail, info, ndir)
      if (info /= 0) cycle

      do idir = 1, ndir
        vjp_ad = 0.0d0
        do j = 1, n
          do i = 1, ldab
            vjp_ad = vjp_ad + dble(dconjg(ab_dir(idir, i, j)) * abd(idir, i, j))
          end do
        end do

        ab_plus = ab_orig + h * ab_dir(idir, 1:ldab, 1:n)
        ab_minus = ab_orig - h * ab_dir(idir, 1:ldab, 1:n)
        call zhbevx(jobz, range, uplo, n, kd, ab_plus, ldab, q, ldq, &
                    0.0d0, 0.0d0, 1, n, abstol, m_fd, w_plus, z_plus, ldz, &
                    work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
        if (info_fd /= 0) cycle
        call zhbevx(jobz, range, uplo, n, kd, ab_minus, ldab, q, ldq, &
                    0.0d0, 0.0d0, 1, n, abstol, m_fd, w_minus, z_minus, ldz, &
                    work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
        if (info_fd /= 0) cycle

        do j = 1, m
          dot_prod = (0.0d0, 0.0d0)
          do i = 1, n
            dot_prod = dot_prod + dconjg(z_orig(i,j)) * z_plus(i,j)
          end do
          if (abs(dot_prod) > 1.0d-10) z_plus(:,j) = z_plus(:,j) * dconjg(dot_prod)/abs(dot_prod)
          dot_prod = (0.0d0, 0.0d0)
          do i = 1, n
            dot_prod = dot_prod + dconjg(z_orig(i,j)) * z_minus(i,j)
          end do
          if (abs(dot_prod) > 1.0d-10) z_minus(:,j) = z_minus(:,j) * dconjg(dot_prod)/abs(dot_prod)
        end do

        vjp_fd = 0.0d0
        do i = 1, m
          dw = (w_plus(i) - w_minus(i)) / (2.0d0*h)
          vjp_fd = vjp_fd + wd(i) * dw
        end do
        do j = 1, m
          do i = 1, n
            vjp_fd = vjp_fd + dble(dconjg(zd(i,j)) * (z_plus(i,j)-z_minus(i,j))) / (2.0d0*h)
          end do
        end do

        if (vjp_ad /= vjp_ad .or. vjp_fd /= vjp_fd) cycle
        rel_err = abs(vjp_fd - vjp_ad) / max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
        max_rel_err = max(max_rel_err, rel_err)
        n_checked = n_checked + 1
        write(*,*) '  it=', it, ' idir=', idir, ' rel_err=', rel_err
      end do
    end do

    write(*,*) 'UPLO=', uplo, ' max_rel_err=', max_rel_err, ' n_checked=', n_checked
    if (n_checked == 0) then
      write(*,*) 'SKIP UPLO=', uplo
    else if (max_rel_err > fail_tol) then
      write(*,*) 'FAIL UPLO=', uplo
    else
      uplo_pass = .true.
      write(*,*) 'PASS UPLO=', uplo
    end if
    if (.not. uplo_pass) suite_all = .false.
  end do

  if (suite_all) then
    write(*,*) 'PASS (ZHBEVX_BV all UPLO)'
  else
    write(*,*) 'FAIL (ZHBEVX_BV)'; stop 1
  end if
end program test_zhbevx_bv
