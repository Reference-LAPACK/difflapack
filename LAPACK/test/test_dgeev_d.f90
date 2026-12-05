! Test program for DGEEV_D: forward-mode derivatives of non-symmetric eigenvalues.
! Case 1: matrix with all-real eigenvalues (diagonal-dominant)
! Case 2: matrix with complex conjugate pairs (embedded rotation block)
! Checks eigenvalue derivatives (all), right eigenvector derivatives (real+complex).

program test_dgeev_d
  use test_precheck_common, only: make_well_separated_general_dp
  implicit none

  integer, parameter :: n = 6
  integer, parameter :: lda = n, ldvl = n, ldvr = n

  integer :: info, info_fd, lwork
  integer :: icase, i, j, k, n_complex
  integer :: iseed(4)
  integer :: perm_fwd(n), perm_bwd(n)

  double precision :: a(lda, n), wr(n), wi(n)
  double precision :: vl(ldvl, n), vr(ldvr, n)
  double precision :: ad(lda, n), wrd(n), wid(n)
  double precision :: vld(ldvl, n), vrd(ldvr, n)
  double precision, allocatable :: work(:), workd(:)

  double precision :: a_orig(lda, n), ad_orig(lda, n)
  double precision :: wr_save(n), wi_save(n), wrd_save(n), wid_save(n)
  double precision :: vr_save(ldvr, n), vrd_save(ldvr, n)
  double precision :: vl_save(ldvl, n), vld_save(ldvl, n)

  double precision :: wr_fwd(n), wi_fwd(n), vr_fwd(ldvr, n), vl_fwd(ldvl, n)
  double precision :: wr_bwd(n), wi_bwd(n), vr_bwd(ldvr, n), vl_bwd(ldvl, n)

  double precision :: rval(1)
  double precision :: h, wrd_fd, wid_fd, rel_err, ref_val
  double precision :: max_err_wr, max_err_wi, max_err_vr
  double precision :: dot_val, col_err, col_ref, col_fd, fd_val
  double precision :: proj_a, proj_f, vnorm_sq
  double precision :: fd_re, fd_im, ad_re, ad_im
  double precision :: cr1, ci1
  logical :: pass

  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  h = 1.0d-6
  pass = .true.

  lwork = 4*n
  allocate(work(lwork), workd(lwork))

  do icase = 1, 2
    write(*,*) '========================================'
    if (icase == 1) then
      write(*,*) 'Case 1: All-real eigenvalues'
    else
      write(*,*) 'Case 2: Complex conjugate pairs'
    end if
    write(*,*) '========================================'

    iseed = (/2398, 2019, 360, 2429/)

    if (icase == 1) then
      do j = 1, n
        do i = 1, n
          call dlarnv(1, iseed, 1, rval)
          a_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
        end do
      end do
      call make_well_separated_general_dp(a_orig, lda, n)
    else
      a_orig = 0.0d0
      a_orig(1,1) = 1.0d0; a_orig(1,2) = -2.0d0
      a_orig(2,1) = 2.0d0; a_orig(2,2) = 1.0d0
      a_orig(3,3) = 5.0d0
      a_orig(4,4) = 7.0d0
      a_orig(5,5) = 9.0d0
      a_orig(6,6) = 11.0d0
      do j = 1, n
        do i = 1, n
          if (i /= j .and. .not. (i <= 2 .and. j <= 2)) then
            call dlarnv(1, iseed, 1, rval)
            a_orig(i, j) = (rval(1) - 0.5d0) * 0.05d0
          end if
        end do
      end do
    end if

    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval)
        ad_orig(i, j) = rval(1) * 2.0d0 - 1.0d0
      end do
    end do

    ! Call DGEEV_D
    a = a_orig; ad = ad_orig
    vrd = 0.0d0; vld = 0.0d0
    wrd = 0.0d0; wid = 0.0d0
    call dgeev_d('V', 'V', n, a, ad, lda, wr, wrd, wi, wid, &
                 vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info)

    if (info == -100) then
      write(*,*) 'SKIP: Near-defective matrix (INFO=-100)'
      cycle
    else if (info == -101) then
      write(*,*) 'SKIP: Repeated eigenvalues (INFO=-101)'
      cycle
    else if (info /= 0) then
      write(*,*) 'ERROR: DGEEV_D returned info =', info
      stop 1
    end if

    n_complex = 0
    do i = 1, n
      if (abs(wi(i)) > 1.0d-8) n_complex = n_complex + 1
    end do
    write(*,*) 'Eigenvalues: ', n - n_complex, ' real,', &
               n_complex, ' complex'

    wr_save = wr; wi_save = wi; wrd_save = wrd; wid_save = wid
    vr_save = vr; vrd_save = vrd; vl_save = vl; vld_save = vld

    ! Forward FD: a + h*ad
    a = a_orig + h * ad_orig
    call dgeev('V', 'V', n, a, lda, wr_fwd, wi_fwd, &
               vl_fwd, ldvl, vr_fwd, ldvr, work, lwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: DGEEV (+h) info =', info_fd
      stop 1
    end if

    ! Backward FD: a - h*ad
    a = a_orig - h * ad_orig
    call dgeev('V', 'V', n, a, lda, wr_bwd, wi_bwd, &
               vl_bwd, ldvl, vr_bwd, ldvr, work, lwork, info_fd)
    if (info_fd /= 0) then
      write(*,*) 'FAIL: DGEEV (-h) info =', info_fd
      stop 1
    end if

    call match_eigs(n, wr_save, wi_save, wr_fwd, wi_fwd, perm_fwd)
    call match_eigs(n, wr_save, wi_save, wr_bwd, wi_bwd, perm_bwd)

    ! --- Check eigenvalue derivatives (all eigenvalues) ---
    max_err_wr = 0.0d0
    max_err_wi = 0.0d0
    do i = 1, n
      wrd_fd = (wr_fwd(perm_fwd(i)) - wr_bwd(perm_bwd(i))) / (2.0d0 * h)
      ref_val = max(abs(wrd_save(i)), abs(wrd_fd), 1.0d-12)
      rel_err = abs(wrd_fd - wrd_save(i)) / ref_val
      max_err_wr = max(max_err_wr, rel_err)

      if (abs(wi_save(i)) > 1.0d-8) then
        wid_fd = (wi_fwd(perm_fwd(i)) - wi_bwd(perm_bwd(i))) / (2.0d0 * h)
        ref_val = max(abs(wid_save(i)), abs(wid_fd), 1.0d-12)
        rel_err = abs(wid_fd - wid_save(i)) / ref_val
        max_err_wi = max(max_err_wi, rel_err)
      end if
    end do
    write(*,*) 'Max rel error (WR):', max_err_wr
    if (n_complex > 0) write(*,*) 'Max rel error (WI):', max_err_wi
    if (max_err_wr > 1.0d-3) then
      write(*,*) 'FAIL: WR derivative error too large'
      pass = .false.
    end if
    if (n_complex > 0 .and. max_err_wi > 1.0d-3) then
      write(*,*) 'FAIL: WI derivative error too large'
      pass = .false.
    end if

    ! --- Check right eigenvector derivatives (all eigenvalues) ---
    ! For each eigenvalue, compare analytical vs central FD.
    ! Project out the v_i component from both to remove normalization gauge.
    max_err_vr = 0.0d0
    i = 1
    do while (i <= n)
      if (abs(wi_save(i)) < 1.0d-8) then
        ! --- Real eigenvalue i ---
        ! Sign-align FD eigenvectors to base
        k = perm_fwd(i)
        dot_val = 0.0d0
        do j = 1, n
          dot_val = dot_val + vr_fwd(j, k) * vr_save(j, i)
        end do
        if (dot_val < 0.0d0) then
          do j = 1, n
            vr_fwd(j, k) = -vr_fwd(j, k)
          end do
        end if

        k = perm_bwd(i)
        dot_val = 0.0d0
        do j = 1, n
          dot_val = dot_val + vr_bwd(j, k) * vr_save(j, i)
        end do
        if (dot_val < 0.0d0) then
          do j = 1, n
            vr_bwd(j, k) = -vr_bwd(j, k)
          end do
        end if

        ! Project out v_i component from both analytical and FD
        vnorm_sq = 0.0d0
        proj_a = 0.0d0
        do j = 1, n
          vnorm_sq = vnorm_sq + vr_save(j,i)**2
        end do
        do j = 1, n
          proj_a = proj_a + vr_save(j,i) * vrd_save(j,i)
        end do
        proj_a = proj_a / vnorm_sq

        col_err = 0.0d0
        col_ref = 0.0d0
        col_fd = 0.0d0
        proj_f = 0.0d0
        do j = 1, n
          fd_val = (vr_fwd(j, perm_fwd(i)) - vr_bwd(j, perm_bwd(i))) &
                   / (2.0d0*h)
          proj_f = proj_f + vr_save(j,i) * fd_val
        end do
        proj_f = proj_f / vnorm_sq
        do j = 1, n
          fd_val = (vr_fwd(j, perm_fwd(i)) - vr_bwd(j, perm_bwd(i))) &
                   / (2.0d0*h)
          ad_re = vrd_save(j,i) - proj_a * vr_save(j,i)
          fd_re = fd_val - proj_f * vr_save(j,i)
          col_err = col_err + (fd_re - ad_re)**2
          col_ref = col_ref + ad_re**2
          col_fd = col_fd + fd_re**2
        end do
        col_ref = max(sqrt(col_ref), sqrt(col_fd), 1.0d-12)
        rel_err = sqrt(col_err) / col_ref
        if (rel_err > max_err_vr) max_err_vr = rel_err
        i = i + 1
      else
        ! --- Complex conjugate pair at (i, i+1) ---
        ! v_i = VR(:,i) + j*VR(:,i+1)
        ! dvr(:,i) = Re(dv_i), dvr(:,i+1) = Im(dv_i)
        ! Sign-align: use dot product of real part columns
        k = perm_fwd(i)
        dot_val = 0.0d0
        do j = 1, n
          dot_val = dot_val + vr_fwd(j,k)*vr_save(j,i) &
                            + vr_fwd(j,k+1)*vr_save(j,i+1)
        end do
        if (dot_val < 0.0d0) then
          do j = 1, n
            vr_fwd(j, k) = -vr_fwd(j, k)
            vr_fwd(j, k+1) = -vr_fwd(j, k+1)
          end do
        end if

        k = perm_bwd(i)
        dot_val = 0.0d0
        do j = 1, n
          dot_val = dot_val + vr_bwd(j,k)*vr_save(j,i) &
                            + vr_bwd(j,k+1)*vr_save(j,i+1)
        end do
        if (dot_val < 0.0d0) then
          do j = 1, n
            vr_bwd(j, k) = -vr_bwd(j, k)
            vr_bwd(j, k+1) = -vr_bwd(j, k+1)
          end do
        end if

        ! Check both real and imag columns together
        ! Project out v_i component: for complex, project out both
        ! Re(v_i) and Im(v_i) components
        vnorm_sq = 0.0d0
        do j = 1, n
          vnorm_sq = vnorm_sq + vr_save(j,i)**2 + vr_save(j,i+1)**2
        end do

        col_err = 0.0d0
        col_ref = 0.0d0
        col_fd = 0.0d0

        ! Compute FD derivative for the real part column
        ! and project out v_i (complex projection)
        ! For complex: dv = dv - Re(conj(v)^T dv / |v|^2) * v
        ! where v = VR(:,i) + j*VR(:,i+1)
        ! conj(v)^T dv = Σ (VR(k,i)*dv_re(k) + VR(k,i+1)*dv_im(k))
        !              + j*Σ (VR(k,i)*dv_im(k) - VR(k,i+1)*dv_re(k))
        ! The real part of this quotient projects along v

        ! Analytical: proj coefficients
        proj_a = 0.0d0  ! real part of conj(v)^T * dv_analytical
        proj_f = 0.0d0  ! imag part
        do j = 1, n
          proj_a = proj_a + vr_save(j,i)*vrd_save(j,i) &
                          + vr_save(j,i+1)*vrd_save(j,i+1)
          proj_f = proj_f + vr_save(j,i)*vrd_save(j,i+1) &
                          - vr_save(j,i+1)*vrd_save(j,i)
        end do
        ! proj coefficients for analytical: pr_a = proj_a/vnorm_sq, pi_a = proj_f/vnorm_sq
        ! projected dv = dv - (pr_a + j*pi_a)*(v_re + j*v_im)
        !              = (dv_re - pr_a*v_re + pi_a*v_im) + j*(dv_im - pr_a*v_im - pi_a*v_re)

        ! FD proj coefficients
        dot_val = 0.0d0  ! real part of conj(v)^T * dv_fd
        fd_val = 0.0d0   ! imag part
        do j = 1, n
          fd_re = (vr_fwd(j, perm_fwd(i)) - vr_bwd(j, perm_bwd(i))) &
                  / (2.0d0*h)
          fd_im = (vr_fwd(j, perm_fwd(i)+1) - vr_bwd(j, perm_bwd(i)+1)) &
                  / (2.0d0*h)
          dot_val = dot_val + vr_save(j,i)*fd_re + vr_save(j,i+1)*fd_im
          fd_val = fd_val + vr_save(j,i)*fd_im - vr_save(j,i+1)*fd_re
        end do

        ! Now compute column-wise error for both columns
        do j = 1, n
          fd_re = (vr_fwd(j, perm_fwd(i)) - vr_bwd(j, perm_bwd(i))) &
                  / (2.0d0*h)
          fd_im = (vr_fwd(j, perm_fwd(i)+1) - vr_bwd(j, perm_bwd(i)+1)) &
                  / (2.0d0*h)
          ! Projected analytical
          ad_re = vrd_save(j,i) &
            - (proj_a*vr_save(j,i) - proj_f*vr_save(j,i+1))/vnorm_sq
          ad_im = vrd_save(j,i+1) &
            - (proj_a*vr_save(j,i+1) + proj_f*vr_save(j,i))/vnorm_sq
          ! Projected FD
          cr1 = fd_re &
            - (dot_val*vr_save(j,i) - fd_val*vr_save(j,i+1))/vnorm_sq
          ci1 = fd_im &
            - (dot_val*vr_save(j,i+1) + fd_val*vr_save(j,i))/vnorm_sq
          col_err = col_err + (cr1 - ad_re)**2 + (ci1 - ad_im)**2
          col_ref = col_ref + ad_re**2 + ad_im**2
          col_fd = col_fd + cr1**2 + ci1**2
        end do

        col_ref = max(sqrt(col_ref), sqrt(col_fd), 1.0d-12)
        rel_err = sqrt(col_err) / col_ref
        if (rel_err > max_err_vr) max_err_vr = rel_err
        i = i + 2
      end if
    end do
    write(*,*) 'Max rel error (VR, all eigs):', max_err_vr
    if (max_err_vr > 1.0d-2) then
      write(*,*) 'FAIL: VR derivative error too large'
      pass = .false.
    end if

    write(*,*) ''
  end do

  deallocate(work, workd)

  if (pass) then
    write(*,*) 'All tests completed successfully!'
  else
    write(*,*) 'FAIL: See errors above.'
    stop 1
  end if

end program test_dgeev_d


subroutine match_eigs(n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm)
  implicit none
  integer, intent(in) :: n_in
  double precision, intent(in) :: wr_ref(n_in), wi_ref(n_in)
  double precision, intent(in) :: wr_tgt(n_in), wi_tgt(n_in)
  integer, intent(out) :: perm(n_in)

  integer :: i, j, best_j
  double precision :: dist, best_dist
  logical :: used(n_in)

  used = .false.
  do i = 1, n_in
    best_dist = 1.0d30
    best_j = i
    do j = 1, n_in
      if (.not. used(j)) then
        dist = (wr_ref(i) - wr_tgt(j))**2 + (wi_ref(i) - wi_tgt(j))**2
        if (dist < best_dist) then
          best_dist = dist
          best_j = j
        end if
      end if
    end do
    perm(i) = best_j
    used(best_j) = .true.
  end do
end subroutine
