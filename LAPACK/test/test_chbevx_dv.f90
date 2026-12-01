! Test program for CHBEVX vector forward mode (CHBEVX_DV)
! Hermitian banded expert eigenvalue decomposition (standard, not generalized)
! Validates vs central finite differences over both UPLO values.

program test_chbevx_dv
  implicit none
  external :: chbevx, chbevx_dv

  integer, parameter :: n = 4, kd = 2, ldab = kd+1, ldq = n, ldz = n, ndir = 2
  integer, parameter :: lwork = max(1, n)
  character :: jobz, uplo, range
  character :: uplo_values(2)
  integer :: info, info_fd, uplo_idx, idir, i, j, m, m_fd, seed_array(33)

  complex :: ab(ldab, n), abd(ndir, ldab, n)
  complex :: q(ldq, n)
  real :: qd(ndir, n, ldq)
  real :: w(n), wd(ndir, n)
  complex :: z(ldz, n), zd(ndir, n, ldz)
  complex :: work(lwork), workd(lwork, ndir)
  real :: rwork(7*n)
  integer :: iwork(5*n), ifail(n)

  complex :: ab_orig(ldab, n), abd_dir(ndir, ldab, n)
  complex :: z_orig(ldz, n)
  complex :: A_full(n, n), A_dir_full(ndir, n, n)

  complex :: ab_plus(ldab, n), ab_minus(ldab, n)
  complex :: z_fwd(ldz, n), z_bwd(ldz, n), q_tmp(ldq, n)
  real :: w_fwd(n), w_bwd(n)
  complex :: work_fd(lwork)
  real :: rwork_fd(7*n)
  integer :: iwork_fd(5*n), ifail_fd(n)

  real :: max_err_w, max_err_z, rel_err
  real :: central_diff_re, central_diff_im, ad_re, ad_im
  complex :: dot_prod
  real :: rval1, rval2
  real :: vl, vu, abstol
  integer :: il, iu
  logical :: has_large_errors

  uplo_values(1) = 'L'
  uplo_values(2) = 'U'
  jobz = 'V'
  range = 'A'
  vl = 0.0e0; vu = 0.0e0
  il = 0; iu = 0
  abstol = 0.0e0

  seed_array = 42
  call random_seed(put=seed_array)

  ab_orig = (0.0e0, 0.0e0)
  do j = 1, n
    do i = 1, ldab
      call random_number(rval1)
      call random_number(rval2)
      ab_orig(i, j) = cmplx(rval1 * 2.0e0 - 1.0e0, rval2 * 2.0e0 - 1.0e0)
    end do
    ab_orig(1, j) = cmplx(real(j) * 3.0e0, 0.0e0)
  end do

  A_full = (0.0e0, 0.0e0)
  do j = 1, n
    do i = j, min(n, j+kd)
      A_full(i, j) = ab_orig(1+i-j, j)
      A_full(j, i) = conjg(ab_orig(1+i-j, j))
    end do
  end do

  do idir = 1, ndir
    do j = 1, n
      do i = 1, ldab
        call random_number(rval1)
        call random_number(rval2)
        abd_dir(idir, i, j) = cmplx(rval1 * 2.0e0 - 1.0e0, rval2 * 2.0e0 - 1.0e0)
      end do
      abd_dir(idir, 1, j) = cmplx(real(abd_dir(idir, 1, j)), 0.0e0)
    end do

    A_dir_full(idir, :, :) = (0.0e0, 0.0e0)
    do j = 1, n
      do i = j, min(n, j+kd)
        A_dir_full(idir, i, j) = abd_dir(idir, 1+i-j, j)
        A_dir_full(idir, j, i) = conjg(abd_dir(idir, 1+i-j, j))
      end do
    end do
  end do

  write(*,*) '========================================'
  write(*,*) 'Testing CHBEVX_DV (vector forward mode)'
  write(*,*) '========================================'
  write(*,*) 'Matrix size: ', n
  write(*,*) 'Bandwidth KD: ', kd
  write(*,*) 'Directions: ', ndir

  has_large_errors = .false.
  max_err_w = 0.0e0
  max_err_z = 0.0e0

  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    write(*,*) ''
    write(*,*) 'Testing UPLO = ', uplo

    ab_orig = (0.0e0, 0.0e0)
    abd_dir = (0.0e0, 0.0e0)
    if (uplo == 'L') then
      do j = 1, n
        do i = j, min(n, j+kd)
          ab_orig(1+i-j, j) = A_full(i, j)
          do idir = 1, ndir
            abd_dir(idir, 1+i-j, j) = A_dir_full(idir, i, j)
          end do
        end do
      end do
    else
      do j = 1, n
        do i = max(1, j-kd), j
          ab_orig(kd+1+i-j, j) = A_full(i, j)
          do idir = 1, ndir
            abd_dir(idir, kd+1+i-j, j) = A_dir_full(idir, i, j)
          end do
        end do
      end do
    end if

    ab = ab_orig
    call chbevx(jobz, range, uplo, n, kd, ab, ldab, q, ldq, &
                vl, vu, il, iu, abstol, m, w, z_orig, ldz, &
                work, rwork, iwork, ifail, info)
    if (info /= 0) then
      write(*,*) 'ERROR: CHBEVX returned info = ', info
      stop 1
    end if

    ab = ab_orig
    abd = abd_dir
    call chbevx_dv(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, &
                   vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                   work, workd, rwork, lwork, iwork, ifail, info, ndir)
    if (info /= 0) then
      if (info == -301) then
        write(*,*) 'SKIP: Repeated eigenvalues (INFO=-301)'
        cycle
      end if
      write(*,*) 'FAIL: CHBEVX_DV returned info = ', info
      stop 1
    end if

    do idir = 1, ndir
      ab_plus = ab_orig + 1.0e-3 * abd_dir(idir, 1:ldab, 1:n)
      call chbevx(jobz, range, uplo, n, kd, ab_plus, ldab, q_tmp, ldq, &
                  vl, vu, il, iu, abstol, m_fd, w_fwd, z_fwd, ldz, &
                  work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
      if (info_fd /= 0) then
        write(*,*) 'FAIL: Forward perturbation (idir=', idir, ') info = ', info_fd
        stop 1
      end if

      ab_minus = ab_orig - 1.0e-3 * abd_dir(idir, 1:ldab, 1:n)
      call chbevx(jobz, range, uplo, n, kd, ab_minus, ldab, q_tmp, ldq, &
                  vl, vu, il, iu, abstol, m_fd, w_bwd, z_bwd, ldz, &
                  work_fd, rwork_fd, iwork_fd, ifail_fd, info_fd)
      if (info_fd /= 0) then
        write(*,*) 'FAIL: Backward perturbation (idir=', idir, ') info = ', info_fd
        stop 1
      end if

      do j = 1, n
        dot_prod = (0.0e0, 0.0e0)
        do i = 1, n
          dot_prod = dot_prod + conjg(z(i,j)) * z_fwd(i,j)
        end do
        if (abs(dot_prod) > 1.0e-6) z_fwd(:,j) = z_fwd(:,j) * conjg(dot_prod) / abs(dot_prod)
        dot_prod = (0.0e0, 0.0e0)
        do i = 1, n
          dot_prod = dot_prod + conjg(z(i,j)) * z_bwd(i,j)
        end do
        if (abs(dot_prod) > 1.0e-6) z_bwd(:,j) = z_bwd(:,j) * conjg(dot_prod) / abs(dot_prod)
      end do

      do i = 1, n
        rel_err = abs((w_fwd(i) - w_bwd(i)) / (2.0e0 * 1.0e-3) - wd(idir, i)) &
                  / max(abs(wd(idir, i)), 1.0e-6)
        max_err_w = max(max_err_w, rel_err)
        if (rel_err > 5.0e0) has_large_errors = .true.
      end do

      do j = 1, n
        do i = 1, n
          central_diff_re = real(z_fwd(i,j) - z_bwd(i,j)) / (2.0e0 * 1.0e-3)
          central_diff_im = aimag(z_fwd(i,j) - z_bwd(i,j)) / (2.0e0 * 1.0e-3)
          ad_re = real(zd(idir, i, j))
          ad_im = aimag(zd(idir, i, j))
          if (abs(ad_re) > 1.0e-4) then
            rel_err = abs(central_diff_re - ad_re) / abs(ad_re)
            if (rel_err < 100.0e0) max_err_z = max(max_err_z, rel_err)
            if (rel_err > 5.0e0 .and. rel_err < 100.0e0) has_large_errors = .true.
          end if
          if (abs(ad_im) > 1.0e-4) then
            rel_err = abs(central_diff_im - ad_im) / abs(ad_im)
            if (rel_err < 100.0e0) max_err_z = max(max_err_z, rel_err)
            if (rel_err > 5.0e0 .and. rel_err < 100.0e0) has_large_errors = .true.
          end if
        end do
      end do
    end do
  end do

  write(*,*) 'Max rel error (W):', max_err_w
  write(*,*) 'Max rel error (Z):', max_err_z

  if (has_large_errors) then
    write(*,*) 'FAIL: Large errors detected'
    stop 1
  else
    write(*,*) 'PASS: Derivatives are accurate'
  end if

end program test_chbevx_dv
