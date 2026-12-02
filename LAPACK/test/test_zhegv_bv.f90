! ZHEGV reverse-vector test: VJP vs FD per direction.
program test_zhegv_bv
  use test_precheck_common, only: has_tiny_eigengap_real_dp
  implicit none

  integer, parameter :: ndir = 2, n_trials = 3
  integer :: idir, it, n_checked
  external :: zhegv, zhegv_bv, zlacpy
  interface
    subroutine dlarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      double precision, intent(out) :: x(*)
    end subroutine
  end interface

  integer, parameter :: n = 4, lda = n, ldb = n, ldz = n
  integer, parameter :: itype = 1

  character :: jobz, uplo
  character :: uplo_values(2)
  integer :: uplo_idx

  integer :: info, lwork
  complex*16 :: a(lda, n), b(ldb, n), z(ldz, n)
  double precision :: w(n)
  complex*16, allocatable :: work(:)
  complex*16, allocatable :: workd_bv(:, :)
  double precision :: rwork(3*n-2), rworkd(3*n-2)

  double precision :: wd(n)
  complex*16 :: zd(ldz, n)
  double precision :: wd_mv(ndir, n)
  complex*16 :: zd_mv(ndir, ldz, n)
  complex*16 :: ad_bv(ndir, lda, n), bd_bv(ndir, ldb, n)

  double precision :: w_orig(n), w_b(n)
  complex*16 :: z_orig(ldz, n), z_b(ldz, n)

  complex*16 :: a_orig(lda, n), b_orig(ldb, n)
  complex*16 :: a_dir(lda, n), b_dir(ldb, n)
  complex*16 :: a_dir_full(ndir, lda, n), b_dir_full(ndir, ldb, n)

  double precision :: vjp_ad, vjp_fd
  double precision :: abs_error, abs_reference, relative_error, max_rel_err
  double precision, parameter :: fail_tol = 5.0d-1
  logical :: fd_ok, suite_all, uplo_pass
  double precision :: rval1(1), rval2(1)

  integer :: i, j
  integer :: iseed(4)

  jobz = 'V'
  uplo_values(1) = 'L'
  uplo_values(2) = 'U'

  lwork = 8*n
  allocate(work(lwork), workd_bv(ndir, lwork))

  suite_all = .true.
  do uplo_idx = 1, 2
    uplo = uplo_values(uplo_idx)
    uplo_pass = .false.

    write(*,*) '========================================'
    write(*,*) 'Testing ZHEGV reverse_vector UPLO=', uplo
    write(*,*) '========================================'

    iseed = (/2505, MOD(2353+(42 + uplo_idx)*7, 4096), MOD(3814+(42 + uplo_idx)*13, 4096), 2*MOD(1489+(42 + uplo_idx)*19, 2048)+1/)

    a = (0.0d0, 0.0d0)
    b = (0.0d0, 0.0d0)
    do i = 1, n
      a(i, i) = dcmplx(dble(i), 0.0d0)
      b(i, i) = dcmplx(dble(n + 3 + i), 0.0d0)
    end do

    if (uplo == 'L') then
      do j = 1, n
        do i = j + 1, n
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          a(i, j) = dcmplx((rval1(1)*2-1)*0.1d0, (rval2(1)*2-1)*0.1d0)
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          b(i, j) = dcmplx((rval1(1)*2-1)*0.08d0, (rval2(1)*2-1)*0.08d0)
        end do
      end do
    else
      do j = 1, n
        do i = 1, j - 1
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          a(i, j) = dcmplx((rval1(1)*2-1)*0.1d0, (rval2(1)*2-1)*0.1d0)
          call dlarnv(1, iseed, 1, rval1)
          call dlarnv(1, iseed, 1, rval2)
          b(i, j) = dcmplx((rval1(1)*2-1)*0.08d0, (rval2(1)*2-1)*0.08d0)
        end do
      end do
    end if

    a_orig = a
    b_orig = b

    a = a_orig
    b = b_orig
    call zhegv(itype, jobz, uplo, n, a, lda, b, ldb, w_orig, work, lwork, rwork, info)
    if (info /= 0) then
      write(*,*) 'SKIP UPLO=', uplo, ': ZHEGV primal info = ', info
    else if (has_tiny_eigengap_real_dp(w_orig, n)) then
      write(*,*) 'SKIP UPLO=', uplo, ': tiny eigenvalue gap'
    else
    call zlacpy('A', n, n, a, lda, z_orig, ldz)

    do i = 1, n
      call dlarnv(1, iseed, 1, rval1)
      wd(i) = rval1(1)
    end do
    do j = 1, n
      do i = 1, n
        call dlarnv(1, iseed, 1, rval1)
        call dlarnv(1, iseed, 1, rval2)
        zd(i, j) = dcmplx(rval1(1), rval2(1))
      end do
    end do

    a_dir_full = (0.0d0, 0.0d0)
    b_dir_full = (0.0d0, 0.0d0)
    do idir = 1, ndir
      if (uplo == 'L') then
        do j = 1, n
          do i = j, n
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            if (i == j) then
              a_dir_full(idir, i, j) = dcmplx((rval1(1)*2-1)*0.15d0, 0.0d0)
              b_dir_full(idir, i, j) = dcmplx((rval2(1)*2-1)*0.12d0, 0.0d0)
            else
              a_dir_full(idir, i, j) = dcmplx((rval1(1)*2-1)*0.15d0, (rval2(1)*2-1)*0.15d0)
              call dlarnv(1, iseed, 1, rval1)
              call dlarnv(1, iseed, 1, rval2)
              b_dir_full(idir, i, j) = dcmplx((rval1(1)*2-1)*0.12d0, (rval2(1)*2-1)*0.12d0)
            end if
          end do
        end do
      else
        do j = 1, n
          do i = 1, j
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            if (i == j) then
              a_dir_full(idir, i, j) = dcmplx((rval1(1)*2-1)*0.15d0, 0.0d0)
              b_dir_full(idir, i, j) = dcmplx((rval2(1)*2-1)*0.12d0, 0.0d0)
            else
              a_dir_full(idir, i, j) = dcmplx((rval1(1)*2-1)*0.15d0, (rval2(1)*2-1)*0.15d0)
              call dlarnv(1, iseed, 1, rval1)
              call dlarnv(1, iseed, 1, rval2)
              b_dir_full(idir, i, j) = dcmplx((rval1(1)*2-1)*0.12d0, (rval2(1)*2-1)*0.12d0)
            end if
          end do
        end do
      end if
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
            zd(i, j) = zd(i, j) * (2.0d0, 0.0d0) - (1.0d0, 1.0d0)
          end do
        end do
      else
        do i = 1, n
          call dlarnv(1, iseed, 1, rval1)
          wd(i) = rval1(1) * 2.0d0 - 1.0d0
        end do
        do j = 1, n
          do i = 1, n
            call dlarnv(1, iseed, 1, rval1)
            call dlarnv(1, iseed, 1, rval2)
            zd(i, j) = dcmplx(rval1(1) * 2.0d0 - 1.0d0, rval2(1) * 2.0d0 - 1.0d0)
          end do
        end do
      end if

      do idir = 1, ndir
        wd_mv(idir, :) = wd
        zd_mv(idir, :, :) = zd
      end do
      work = (0.0d0, 0.0d0)
      workd_bv = (0.0d0, 0.0d0)
      call zhegv_bv(itype, jobz, uplo, n, a_orig, ad_bv, lda, b_orig, bd_bv, ldb, w_b, wd_mv, z_b, zd_mv, ldz, &
           work, workd_bv, lwork, rwork, rworkd, info, ndir)
      if (info /= 0) cycle

      do idir = 1, ndir
        a_dir(:, :) = a_dir_full(idir, :, :)
        b_dir(:, :) = b_dir_full(idir, :, :)

        call check_vjp_against_fd(idir, fd_ok, relative_error)
        if (.not. fd_ok) cycle
        max_rel_err = max(max_rel_err, relative_error)
        n_checked = n_checked + 1
      end do
    end do

    write(*,*) 'UPLO=', uplo, ' max relative error =', max_rel_err, ' n_checked=', n_checked
    if (n_checked == 0) then
      write(*,*) 'SKIP UPLO=', uplo, ': no successful FD checks'
    else if (max_rel_err > fail_tol) then
      write(*,*) 'FAIL UPLO=', uplo, ': VJP vs FD mismatch'
    else
      uplo_pass = .true.
      write(*,*) 'PASS UPLO=', uplo
    end if
    end if

    if (.not. uplo_pass) suite_all = .false.
  end do

  if (suite_all) then
    write(*,*) 'PASS (ZHEGV reverse_vector, all UPLO)'
  else
    write(*,*) 'SUITE_NOT_OK (ZHEGV reverse_vector)'
  end if

  deallocate(work, workd_bv)

contains

  subroutine check_vjp_against_fd(idir_in, ok, rel_out)
    integer, intent(in) :: idir_in
    logical, intent(out) :: ok
    double precision, intent(out) :: rel_out
    integer :: ierr, ii, jj

    ok = .false.
    rel_out = 0.0d0

    vjp_ad = 0.0d0
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          vjp_ad = vjp_ad + dble(dconjg(a_dir(ii, jj)) * ad_bv(idir_in, ii, jj)) &
                          + dble(dconjg(b_dir(ii, jj)) * bd_bv(idir_in, ii, jj))
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          vjp_ad = vjp_ad + dble(dconjg(a_dir(ii, jj)) * ad_bv(idir_in, ii, jj)) &
                          + dble(dconjg(b_dir(ii, jj)) * bd_bv(idir_in, ii, jj))
        end do
      end do
    end if

    call vjp_fd_reference(vjp_fd, ierr)
    if (ierr /= 0) return
    abs_error = abs(vjp_fd - vjp_ad)
    abs_reference = max(abs(vjp_ad), abs(vjp_fd), 1.0d-10)
    rel_out = abs_error / abs_reference
    ok = .true.
  end subroutine check_vjp_against_fd

  subroutine vjp_fd_reference(vjp_fd_out, ierr)
    double precision, intent(out) :: vjp_fd_out
    integer, intent(out) :: ierr

    double precision, parameter :: hdp = 1.0d-5
    integer :: ii, jj, infod
    double precision :: wpl(n), wmi(n)
    complex*16 :: aplus(lda, n), aminus(lda, n)
    complex*16 :: bplus(ldb, n), bminus(ldb, n)
    complex*16 :: zref(ldz, n), zpl(ldz, n), zmi(ldz, n)
    complex*16 :: b_den(n, n)
    double precision :: rwork_fd(3*n-2)
    double precision :: acc, dwd
    complex*16 :: dzd_c

    ierr = 0
    vjp_fd_out = 0.0d0

    b_den = dense_herm_b(uplo, b_orig, ldb, n)
    zref = z_orig

    aplus = (0.0d0, 0.0d0)
    aminus = (0.0d0, 0.0d0)
    bplus = (0.0d0, 0.0d0)
    bminus = (0.0d0, 0.0d0)
    if (uplo == 'L') then
      do jj = 1, n
        do ii = jj, n
          aplus(ii, jj) = a_orig(ii, jj) + hdp * a_dir(ii, jj)
          aminus(ii, jj) = a_orig(ii, jj) - hdp * a_dir(ii, jj)
          bplus(ii, jj) = b_orig(ii, jj) + hdp * b_dir(ii, jj)
          bminus(ii, jj) = b_orig(ii, jj) - hdp * b_dir(ii, jj)
        end do
      end do
    else
      do jj = 1, n
        do ii = 1, jj
          aplus(ii, jj) = a_orig(ii, jj) + hdp * a_dir(ii, jj)
          aminus(ii, jj) = a_orig(ii, jj) - hdp * a_dir(ii, jj)
          bplus(ii, jj) = b_orig(ii, jj) + hdp * b_dir(ii, jj)
          bminus(ii, jj) = b_orig(ii, jj) - hdp * b_dir(ii, jj)
        end do
      end do
    end if

    call zhegv(itype, jobz, uplo, n, aplus, lda, bplus, ldb, wpl, work, lwork, rwork_fd, infod)
    if (infod /= 0) then; ierr = 1; return; end if
    call zlacpy('A', n, n, aplus, lda, zpl, ldz)

    call zhegv(itype, jobz, uplo, n, aminus, lda, bminus, ldb, wmi, work, lwork, rwork_fd, infod)
    if (infod /= 0) then; ierr = 2; return; end if
    call zlacpy('A', n, n, aminus, lda, zmi, ldz)

    call align_eigpairs_z(n, ldz, zref, wpl, zpl, b_den)
    call align_eigpairs_z(n, ldz, zref, wmi, zmi, b_den)
    call phase_align_z(n, ldz, zref, zpl, b_den)
    call phase_align_z(n, ldz, zref, zmi, b_den)

    acc = 0.0d0
    do ii = 1, n
      dwd = (wpl(ii) - wmi(ii)) / (2.0d0 * hdp)
      acc = acc + wd(ii) * dwd
    end do
    do jj = 1, n
      do ii = 1, n
        dzd_c = (zpl(ii, jj) - zmi(ii, jj)) / (2.0d0 * hdp)
        acc = acc + dble(dconjg(zd(ii, jj)) * dzd_c)
      end do
    end do

    vjp_fd_out = acc
  end subroutine vjp_fd_reference

  subroutine phase_align_z(m_in, ldz_in, zref, zcols, b_den)
    integer, intent(in) :: m_in, ldz_in
    complex*16, intent(in) :: zref(ldz_in, m_in), b_den(n, n)
    complex*16, intent(inout) :: zcols(ldz_in, m_in)
    integer :: jj, ii, kk
    complex*16 :: dot_b, bz

    do jj = 1, m_in
      dot_b = (0.0d0, 0.0d0)
      do ii = 1, n
        bz = (0.0d0, 0.0d0)
        do kk = 1, n
          bz = bz + b_den(ii, kk) * zcols(kk, jj)
        end do
        dot_b = dot_b + dconjg(zref(ii, jj)) * bz
      end do
      if (abs(dot_b) > 1.0d-10) then
        zcols(:, jj) = zcols(:, jj) * dconjg(dot_b) / abs(dot_b)
      end if
    end do
  end subroutine phase_align_z

  function dense_herm_b(uploc, g, ldg, nn) result(gfull)
    character, intent(in) :: uploc
    integer, intent(in) :: ldg, nn
    complex*16, intent(in) :: g(ldg, *)
    complex*16 :: gfull(nn, nn)
    integer :: ic, jc

    gfull = (0.0d0, 0.0d0)
    if (uploc == 'L') then
      do jc = 1, nn
        do ic = jc, nn
          gfull(ic, jc) = g(ic, jc)
          gfull(jc, ic) = dconjg(g(ic, jc))
        end do
      end do
    else
      do jc = 1, nn
        do ic = 1, jc
          gfull(ic, jc) = g(ic, jc)
          gfull(jc, ic) = dconjg(g(ic, jc))
        end do
      end do
    end if
  end function dense_herm_b

  subroutine align_eigpairs_z(m_in, ldz_in, z_ref, w_in, z_in, b_den)
    integer, intent(in) :: m_in, ldz_in
    complex*16, intent(in) :: z_ref(ldz_in, m_in), b_den(n, n)
    double precision, intent(inout) :: w_in(m_in)
    complex*16, intent(inout) :: z_in(ldz_in, m_in)
    integer :: best_perm(m_in), perm(m_in), k
    logical :: used(m_in)
    double precision :: best_score, wtmp(m_in)
    complex*16 :: ztmp(ldz_in, m_in)

    if (m_in < 1) return
    best_score = -1.0d30
    used = .false.
    call perm_search_z(1, m_in, ldz_in, z_ref, z_in, b_den, used, perm, best_perm, best_score, 0.0d0)
    do k = 1, m_in
      wtmp(k) = w_in(best_perm(k))
      ztmp(:, k) = z_in(:, best_perm(k))
    end do
    w_in = wtmp
    z_in = ztmp
  end subroutine align_eigpairs_z

  recursive subroutine perm_search_z(depth, m_in, ldz_in, z_ref, z_tgt, b_den, used, perm, best_perm, best_score, cur_score)
    integer, intent(in) :: depth, m_in, ldz_in
    complex*16, intent(in) :: z_ref(ldz_in, m_in), z_tgt(ldz_in, m_in), b_den(n, n)
    logical, intent(inout) :: used(m_in)
    integer, intent(inout) :: perm(m_in), best_perm(m_in)
    double precision, intent(inout) :: best_score
    double precision, intent(in) :: cur_score
    integer :: jj, kk, ll
    complex*16 :: ov, tmpv

    if (depth > m_in) then
      if (cur_score > best_score) then
        best_score = cur_score
        best_perm = perm
      end if
      return
    end if

    do jj = 1, m_in
      if (used(jj)) cycle
      ov = (0.0d0, 0.0d0)
      do kk = 1, n
        tmpv = (0.0d0, 0.0d0)
        do ll = 1, n
          tmpv = tmpv + b_den(kk, ll) * z_tgt(ll, jj)
        end do
        ov = ov + dconjg(z_ref(kk, depth)) * tmpv
      end do
      used(jj) = .true.
      perm(depth) = jj
      call perm_search_z(depth + 1, m_in, ldz_in, z_ref, z_tgt, b_den, used, perm, best_perm, best_score, &
          cur_score + abs(ov))
      used(jj) = .false.
    end do
  end subroutine perm_search_z

end program test_zhegv_bv
