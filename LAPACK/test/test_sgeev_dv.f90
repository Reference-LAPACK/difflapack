! Test program for SGEEV_DV: vector forward-mode derivatives of non-symmetric eigenvalues.
! Validates eigenvalue derivatives (all) and right eigenvector derivatives (real+complex).
program test_sgeev_dv
  use test_precheck_common, only: make_well_separated_general_sp
  implicit none
  external :: sgeev, sgeev_dv
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 6, lda = n, ldvl = n, ldvr = n, ndir = 2
  integer :: info, info_fd, lwork, i, j, k, idir, iseed(4)
  integer :: perm_fwd(n), perm_bwd(n)
  real :: a(lda,n), ad(ndir, lda, n), wr(n), wi(n), wrd(ndir, n), wid(ndir, n)
  real :: vl(ldvl,n), vr(ldvr,n), vld(ndir, ldvl, n), vrd(ndir, ldvr, n)
  real :: a_orig(lda,n)
  real :: wr_fwd(n), wi_fwd(n), wr_bwd(n), wi_bwd(n)
  real :: vl_fwd(ldvl,n), vr_fwd(ldvr,n), vl_bwd(ldvl,n), vr_bwd(ldvr,n)
  real, allocatable :: work(:), workd(:,:)
  real :: rval(1), h_val, wrd_fd, wid_fd, rel_err, ref_val
  real :: max_err_wr, max_err_wi, max_err_vr
  real :: dot_val, col_err, col_ref, col_fd, fd_val
  real :: proj_a, proj_f, vnorm_sq, fd_re, fd_im, ad_re, ad_im
  real :: cr1, ci1
  logical :: pass

  lwork = 4*n
  allocate(work(lwork), workd(ndir, lwork))
  iseed = (/4046, 170, 1890, 443/)

  do j = 1, n
    do i = 1, n
      call slarnv(1, iseed, 1, rval)
      a_orig(i,j) = 2.0e0*rval(1) - 1.0e0
    end do
  end do
  call make_well_separated_general_sp(a_orig, lda, n)

  do idir = 1, ndir
    do j = 1, n
      do i = 1, n
        call slarnv(1, iseed, 1, rval)
        ad(idir, i, j) = 2.0e0*rval(1) - 1.0e0
      end do
    end do
  end do

  a = a_orig
  call sgeev_dv('V','V',n,a,ad,lda,wr,wrd,wi,wid,vl,vld,ldvl,vr,vrd,ldvr,work,workd,lwork,info,ndir)
  if (info /= 0) then
    write(*,*) 'FAIL: SGEEV_DV info =', info
    deallocate(work, workd)
    stop 1
  end if

  h_val = 1.0e-3
  max_err_wr = 0.0e0
  max_err_wi = 0.0e0
  max_err_vr = 0.0e0
  pass = .true.

  do idir = 1, ndir
    a = a_orig + h_val * ad(idir, :, :)
    call sgeev('V','V',n,a,lda,wr_fwd,wi_fwd,vl_fwd,ldvl,vr_fwd,ldvr,work,lwork,info_fd)
    if (info_fd /= 0) cycle

    a = a_orig - h_val * ad(idir, :, :)
    call sgeev('V','V',n,a,lda,wr_bwd,wi_bwd,vl_bwd,ldvl,vr_bwd,ldvr,work,lwork,info_fd)
    if (info_fd /= 0) cycle

    call match_eigs_sp(n, wr, wi, wr_fwd, wi_fwd, perm_fwd)
    call match_eigs_sp(n, wr, wi, wr_bwd, wi_bwd, perm_bwd)

    ! --- Check eigenvalue derivatives ---
    do i = 1, n
      wrd_fd = (wr_fwd(perm_fwd(i)) - wr_bwd(perm_bwd(i))) / (2.0e0 * h_val)
      ref_val = max(abs(wrd(idir, i)), abs(wrd_fd), 1.0e-6)
      rel_err = abs(wrd_fd - wrd(idir, i)) / ref_val
      max_err_wr = max(max_err_wr, rel_err)

      if (abs(wi(i)) > 1.0e-4) then
        wid_fd = (wi_fwd(perm_fwd(i)) - wi_bwd(perm_bwd(i))) / (2.0e0 * h_val)
        ref_val = max(abs(wid(idir, i)), abs(wid_fd), 1.0e-6)
        rel_err = abs(wid_fd - wid(idir, i)) / ref_val
        max_err_wi = max(max_err_wi, rel_err)
      end if
    end do

    ! --- Check right eigenvector derivatives ---
    i = 1
    do while (i <= n)
      if (abs(wi(i)) < 1.0e-4) then
        ! Real eigenvalue
        k = perm_fwd(i)
        dot_val = 0.0e0
        do j = 1, n
          dot_val = dot_val + vr_fwd(j, k) * vr(j, i)
        end do
        if (dot_val < 0.0e0) then
          do j = 1, n
            vr_fwd(j, k) = -vr_fwd(j, k)
          end do
        end if

        k = perm_bwd(i)
        dot_val = 0.0e0
        do j = 1, n
          dot_val = dot_val + vr_bwd(j, k) * vr(j, i)
        end do
        if (dot_val < 0.0e0) then
          do j = 1, n
            vr_bwd(j, k) = -vr_bwd(j, k)
          end do
        end if

        vnorm_sq = 0.0e0
        proj_a = 0.0e0
        do j = 1, n
          vnorm_sq = vnorm_sq + vr(j,i)**2
        end do
        do j = 1, n
          proj_a = proj_a + vr(j,i) * vrd(idir, j, i)
        end do
        proj_a = proj_a / vnorm_sq

        col_err = 0.0e0
        col_ref = 0.0e0
        col_fd = 0.0e0
        proj_f = 0.0e0
        do j = 1, n
          fd_val = (vr_fwd(j, perm_fwd(i)) - vr_bwd(j, perm_bwd(i))) / (2.0e0*h_val)
          proj_f = proj_f + vr(j,i) * fd_val
        end do
        proj_f = proj_f / vnorm_sq
        do j = 1, n
          fd_val = (vr_fwd(j, perm_fwd(i)) - vr_bwd(j, perm_bwd(i))) / (2.0e0*h_val)
          ad_re = vrd(idir, j, i) - proj_a * vr(j, i)
          fd_re = fd_val - proj_f * vr(j, i)
          col_err = col_err + (fd_re - ad_re)**2
          col_ref = col_ref + ad_re**2
          col_fd = col_fd + fd_re**2
        end do
        col_ref = max(sqrt(col_ref), sqrt(col_fd), 1.0e-6)
        rel_err = sqrt(col_err) / col_ref
        if (rel_err > max_err_vr) max_err_vr = rel_err
        i = i + 1
      else
        ! Complex conjugate pair at (i, i+1)
        ! Phase-align perturbed eigenvectors using full complex rotation
        k = perm_fwd(i)
        proj_a = 0.0e0
        proj_f = 0.0e0
        do j = 1, n
          proj_a = proj_a + vr(j,i)*vr_fwd(j,k) &
                           + vr(j,i+1)*vr_fwd(j,k+1)
          proj_f = proj_f + vr(j,i)*vr_fwd(j,k+1) &
                           - vr(j,i+1)*vr_fwd(j,k)
        end do
        vnorm_sq = sqrt(proj_a**2 + proj_f**2)
        if (vnorm_sq > 1.0e-10) then
          cr1 = proj_a / vnorm_sq
          ci1 = proj_f / vnorm_sq
          do j = 1, n
            fd_re = cr1*vr_fwd(j,k) + ci1*vr_fwd(j,k+1)
            fd_im = cr1*vr_fwd(j,k+1) - ci1*vr_fwd(j,k)
            vr_fwd(j,k) = fd_re
            vr_fwd(j,k+1) = fd_im
          end do
        end if

        k = perm_bwd(i)
        proj_a = 0.0e0
        proj_f = 0.0e0
        do j = 1, n
          proj_a = proj_a + vr(j,i)*vr_bwd(j,k) &
                           + vr(j,i+1)*vr_bwd(j,k+1)
          proj_f = proj_f + vr(j,i)*vr_bwd(j,k+1) &
                           - vr(j,i+1)*vr_bwd(j,k)
        end do
        vnorm_sq = sqrt(proj_a**2 + proj_f**2)
        if (vnorm_sq > 1.0e-10) then
          cr1 = proj_a / vnorm_sq
          ci1 = proj_f / vnorm_sq
          do j = 1, n
            fd_re = cr1*vr_bwd(j,k) + ci1*vr_bwd(j,k+1)
            fd_im = cr1*vr_bwd(j,k+1) - ci1*vr_bwd(j,k)
            vr_bwd(j,k) = fd_re
            vr_bwd(j,k+1) = fd_im
          end do
        end if

        vnorm_sq = 0.0e0
        do j = 1, n
          vnorm_sq = vnorm_sq + vr(j,i)**2 + vr(j,i+1)**2
        end do

        col_err = 0.0e0
        col_ref = 0.0e0
        col_fd = 0.0e0

        ! Analytical projection coefficients: conj(v)^T * dv_analytical
        proj_a = 0.0e0
        proj_f = 0.0e0
        do j = 1, n
          proj_a = proj_a + vr(j,i)*vrd(idir,j,i) + vr(j,i+1)*vrd(idir,j,i+1)
          proj_f = proj_f + vr(j,i)*vrd(idir,j,i+1) - vr(j,i+1)*vrd(idir,j,i)
        end do

        ! FD projection coefficients: conj(v)^T * dv_fd
        dot_val = 0.0e0
        fd_val = 0.0e0
        do j = 1, n
          fd_re = (vr_fwd(j, perm_fwd(i)) - vr_bwd(j, perm_bwd(i))) / (2.0e0*h_val)
          fd_im = (vr_fwd(j, perm_fwd(i)+1) - vr_bwd(j, perm_bwd(i)+1)) / (2.0e0*h_val)
          dot_val = dot_val + vr(j,i)*fd_re + vr(j,i+1)*fd_im
          fd_val = fd_val + vr(j,i)*fd_im - vr(j,i+1)*fd_re
        end do

        do j = 1, n
          fd_re = (vr_fwd(j, perm_fwd(i)) - vr_bwd(j, perm_bwd(i))) / (2.0e0*h_val)
          fd_im = (vr_fwd(j, perm_fwd(i)+1) - vr_bwd(j, perm_bwd(i)+1)) / (2.0e0*h_val)
          ad_re = vrd(idir,j,i) &
            - (proj_a*vr(j,i) - proj_f*vr(j,i+1))/vnorm_sq
          ad_im = vrd(idir,j,i+1) &
            - (proj_a*vr(j,i+1) + proj_f*vr(j,i))/vnorm_sq
          cr1 = fd_re &
            - (dot_val*vr(j,i) - fd_val*vr(j,i+1))/vnorm_sq
          ci1 = fd_im &
            - (dot_val*vr(j,i+1) + fd_val*vr(j,i))/vnorm_sq
          col_err = col_err + (cr1 - ad_re)**2 + (ci1 - ad_im)**2
          col_ref = col_ref + ad_re**2 + ad_im**2
          col_fd = col_fd + cr1**2 + ci1**2
        end do

        col_ref = max(sqrt(col_ref), sqrt(col_fd), 1.0e-6)
        rel_err = sqrt(col_err) / col_ref
        if (rel_err > max_err_vr) max_err_vr = rel_err
        i = i + 2
      end if
    end do
  end do

  write(*,*) 'Max rel error (WR):', max_err_wr
  write(*,*) 'Max rel error (WI):', max_err_wi
  write(*,*) 'Max rel error (VR):', max_err_vr

  if (max_err_wr > 5.0e-2) then
    write(*,*) 'FAIL: WR derivative error too large'
    pass = .false.
  end if
  if (max_err_wi > 5.0e-2) then
    write(*,*) 'FAIL: WI derivative error too large'
    pass = .false.
  end if
  if (max_err_vr > 1.0e-1) then
    write(*,*) 'FAIL: VR derivative error too large'
    pass = .false.
  end if

  if (pass) then
    write(*,*) 'All tests completed successfully!'
  else
    write(*,*) 'FAIL: See errors above.'
    deallocate(work, workd)
    stop 1
  end if
  deallocate(work, workd)
end program test_sgeev_dv


subroutine match_eigs_sp(n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm)
  implicit none
  integer, intent(in) :: n_in
  real, intent(in) :: wr_ref(n_in), wi_ref(n_in)
  real, intent(in) :: wr_tgt(n_in), wi_tgt(n_in)
  integer, intent(out) :: perm(n_in)

  integer :: i, j, best_j
  real :: dist, best_dist
  logical :: used(n_in)

  used = .false.
  do i = 1, n_in
    best_dist = huge(1.0e0)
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
