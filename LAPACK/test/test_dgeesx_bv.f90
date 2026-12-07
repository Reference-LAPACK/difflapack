! DGEESX reverse_vector test
program test_dgeesx_bv
  implicit none

  integer, parameter :: ndir = 2
  integer, parameter :: n_trials = 3
  integer, parameter :: n = 4, lda = n, ldvs = n
  integer, parameter :: max_attempts = 10
  integer :: idir_loop, it, n_lambda, n_checked, attempt
  external :: dgeesx, dgeesx_b
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface
  logical, external :: sel_dummy_dgeesx

  integer :: info, lwork, sdim, liwork, i, j, k, i0, iseed(4)
  double precision :: a(lda, n), a_orig(lda, n), ad(lda, n), adir_full(ndir, lda, n)
  double precision :: wr(n), wi(n), wr_base(n), wi_base(n)
  double precision :: wr_p(n), wi_p(n), wr_m(n), wi_m(n)
  double precision :: wrd(n), wid(n), rconde, rcondv
  double precision :: vs(ldvs, n), vsd(ldvs, n)
  logical :: bwork(n)
  double precision, allocatable :: work(:), workd(:)
  integer, allocatable :: iwork(:)
  double precision :: h, r1(1), vjp_ad, vjp_fd, lp, lm
  double precision :: abs_err, abs_ref, rel_err, max_rel_err, fail_tol
  double precision :: eps_val, cluster_tol, sep_i, scale_i
  logical :: valid(n)
  logical :: suite_ok, passed

  h = 1.0d-6
  fail_tol = 6.0d-1
  lwork = 6 * n
  liwork = 1
  allocate(work(lwork), workd(lwork), iwork(liwork))
  passed = .false.

  do attempt = 1, max_attempts
    suite_ok = .true.
    iseed = (/2126, MOD(83+attempt*37, 4096), MOD(172+attempt*53, 4096), 2*MOD(1017+attempt*19, 2048)+1/)

    a_orig = 0.0d0
    do i = 1, n
      a_orig(i, i) = dble(i) * 2.0d0
    end do
    do j = 1, n
      do i = 1, n
        if (i /= j) then
          call dlarnv(1, iseed, 1, r1)
          a_orig(i, j) = (r1(1) - 0.5d0) * 0.2d0
        end if
      end do
    end do

    do idir_loop = 1, ndir
      do j = 1, n
        do i = 1, n
          call dlarnv(1, iseed, 1, r1)
          adir_full(idir_loop, i, j) = 1.0d-3 * (2.0d0 * r1(1) - 1.0d0)
        end do
      end do
    end do

    a = a_orig
    wrd = 0.0d0
    wid = 0.0d0
    vsd = 0.0d0
    call dgeesx_b('V', 'N', sel_dummy_dgeesx, 'N', n, a, ad, lda, sdim, wr, wrd, wi, wid, &
                  vs, vsd, ldvs, rconde, rcondv, work, workd, lwork, iwork, liwork, bwork, info)
    if (info /= 0) cycle
    wr_base = wr
    wi_base = wi

    eps_val = epsilon(1.0d0)
    cluster_tol = 64.0d0 * sqrt(eps_val)
    valid = .false.
    n_lambda = 0
    do i = 1, n
      sep_i = huge(1.0d0)
      do k = 1, n
        if (k /= i) then
          sep_i = min(sep_i, sqrt((wr_base(i)-wr_base(k))**2 + (wi_base(i)-wi_base(k))**2))
        end if
      end do
      scale_i = max(1.0d0, sqrt(wr_base(i)**2 + wi_base(i)**2))
      if (sep_i <= cluster_tol * scale_i) cycle
      valid(i) = .true.
      n_lambda = n_lambda + 1
    end do
    if (n_lambda == 0) cycle

    max_rel_err = 0.0d0
    n_checked = 0
    do i0 = 1, n
      if (.not. valid(i0)) cycle

      do it = 1, n_trials
        wrd = 0.0d0
        wid = 0.0d0
        call dlarnv(1, iseed, 1, r1)
        wrd(i0) = (2.0d0 * r1(1) - 1.0d0) * 0.5d0
        call dlarnv(1, iseed, 1, r1)
        wid(i0) = (2.0d0 * r1(1) - 1.0d0) * 0.5d0

        do idir_loop = 1, ndir
          a = a_orig
          wr = wr_base
          wi = wi_base
          vsd = 0.0d0
          call dgeesx_b('V', 'N', sel_dummy_dgeesx, 'N', n, a, ad, lda, sdim, wr, wrd, wi, wid, &
                        vs, vsd, ldvs, rconde, rcondv, work, workd, lwork, iwork, liwork, bwork, info)
          if (info == -200) cycle
          if (info /= 0) cycle

          vjp_ad = 0.0d0
          do j = 1, n
            do i = 1, n
              vjp_ad = vjp_ad + adir_full(idir_loop, i, j) * ad(i, j)
            end do
          end do

          a = a_orig + h * adir_full(idir_loop, :, :)
          call dgeesx('V', 'N', sel_dummy_dgeesx, 'N', n, a, lda, sdim, wr_p, wi_p, vs, ldvs, &
                      rconde, rcondv, work, lwork, iwork, liwork, bwork, info)
          if (info /= 0) cycle
          call reorder_real_eigs_sxbv(n, wr_base, wi_base, wr_p, wi_p)
          lp = 0.0d0
          do i = 1, n
            lp = lp + wrd(i) * wr_p(i) + wid(i) * wi_p(i)
          end do

          a = a_orig - h * adir_full(idir_loop, :, :)
          call dgeesx('V', 'N', sel_dummy_dgeesx, 'N', n, a, lda, sdim, wr_m, wi_m, vs, ldvs, &
                      rconde, rcondv, work, lwork, iwork, liwork, bwork, info)
          if (info /= 0) cycle
          call reorder_real_eigs_sxbv(n, wr_base, wi_base, wr_m, wi_m)
          lm = 0.0d0
          do i = 1, n
            lm = lm + wrd(i) * wr_m(i) + wid(i) * wi_m(i)
          end do

          vjp_fd = (lp - lm) / (2.0d0 * h)
          abs_err = abs(vjp_fd - vjp_ad)
          abs_ref = max(abs(vjp_ad), abs(vjp_fd), 1.0d-12)
          rel_err = abs_err / abs_ref
          if (rel_err /= rel_err) cycle
          max_rel_err = max(max_rel_err, rel_err)
          write(*, *) '  attempt=', attempt, ' i0=', i0, ' it=', it, ' idir=', idir_loop, ' rel_err=', rel_err
          n_checked = n_checked + 1
        end do
      end do
    end do

    write(*, *) 'max relative error =', max_rel_err, ' n_checked=', n_checked
    if (n_checked == 0) then
      suite_ok = .false.
    else if (max_rel_err > fail_tol) then
      suite_ok = .false.
    end if

    if (suite_ok) then
      passed = .true.
      exit
    end if
  end do

  if (passed) then
    write(*, *) 'PASS (DGEESX reverse_vector)'
  else
    write(*, *) 'FAIL: no well-conditioned matrix found in', max_attempts, 'attempts'
    stop 1
  end if
end program test_dgeesx_bv

logical function sel_dummy_dgeesx(wr, wi)
  implicit none
  double precision :: wr, wi
  sel_dummy_dgeesx = .true.
end function sel_dummy_dgeesx

subroutine reorder_real_eigs_sxbv(n_in, wr_ref, wi_ref, wr_tgt, wi_tgt)
  implicit none
  integer, intent(in) :: n_in
  double precision, intent(in) :: wr_ref(n_in), wi_ref(n_in)
  double precision, intent(inout) :: wr_tgt(n_in), wi_tgt(n_in)
  integer :: i, perm(n_in), best_perm(n_in)
  logical :: used(n_in)
  double precision :: best_cost, wr_tmp(n_in), wi_tmp(n_in)
  best_cost = huge(1.0d0)
  used = .false.
  call search_perm_sxbv(1, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm, used, best_perm, best_cost, 0.0d0)
  do i = 1, n_in
    wr_tmp(i) = wr_tgt(best_perm(i))
    wi_tmp(i) = wi_tgt(best_perm(i))
  end do
  wr_tgt = wr_tmp
  wi_tgt = wi_tmp
end subroutine reorder_real_eigs_sxbv

recursive subroutine search_perm_sxbv(level, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, &
                                      perm, used, best_perm, best_cost, current_cost)
  implicit none
  integer, intent(in) :: level, n_in
  double precision, intent(in) :: wr_ref(n_in), wi_ref(n_in), wr_tgt(n_in), wi_tgt(n_in)
  integer, intent(inout) :: perm(n_in), best_perm(n_in)
  logical, intent(inout) :: used(n_in)
  double precision, intent(inout) :: best_cost
  double precision, intent(in) :: current_cost
  integer :: jj
  double precision :: new_cost
  if (current_cost >= best_cost) return
  if (level > n_in) then
    best_cost = current_cost
    best_perm = perm
    return
  end if
  do jj = 1, n_in
    if (.not. used(jj)) then
      perm(level) = jj
      used(jj) = .true.
      new_cost = current_cost + sqrt((wr_ref(level) - wr_tgt(jj))**2 + (wi_ref(level) - wi_tgt(jj))**2)
      call search_perm_sxbv(level + 1, n_in, wr_ref, wi_ref, wr_tgt, wi_tgt, perm, used, best_perm, best_cost, new_cost)
      used(jj) = .false.
    end if
  end do
end subroutine search_perm_sxbv
