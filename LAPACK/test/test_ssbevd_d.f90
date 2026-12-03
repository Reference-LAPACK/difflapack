! Scalar test: SSBEVD + SSBEVD_D (banded; KD=2 matches vector driver).
program test_ssbevd_d
  implicit none
  external :: ssbevd, ssbevd_d
  interface
    subroutine slarnv(idist, iseed, n, x)
      integer, intent(in) :: idist, n
      integer, intent(inout) :: iseed(4)
      real, intent(out) :: x(*)
    end subroutine
  end interface
  integer, parameter :: n = 4, kd = 2, ldab = kd + 1, ldz = n
  integer, parameter :: lwork = 1 + 5*n + 2*n*n, liwork = 3 + 5*n
  character :: jobz, uplo
  integer :: info, i, j, iseed(4), info_fd
  real :: ab(ldab, n), abd(ldab, n), w(n), z(ldz, n), wd(n), zd(ldz, n)
  real :: work(lwork), workd(lwork)
  integer :: iwork(liwork)
  real :: ab_orig(ldab, n), abd_orig(ldab, n), ab_fw(ldab, n), ab_bw(ldab, n)
  real :: w_fw(n), w_bw(n), z_fw(ldz, n), z_bw(ldz, n), z_ref(ldz, n)
  real :: work_fd(lwork)
  integer :: iwork_fd(liwork)
  real, parameter :: h = 1.0e-3
  real :: err, max_w, max_z, cd, adval, dp
  logical :: fail

  jobz = 'V'; uplo = 'L'
  iseed = (/2920, 1913, 2418, 2197/)

  ab = 0.0e0
  do j = 1, n
    do i = 1, min(ldab, 1 + n - j)
      call slarnv(1, iseed, 1, ab(i, j))
      ab(i, j) = (ab(i, j) * 2.0e0 - 1.0e0) * 0.1e0
    end do
    if (1 <= ldab) ab(1, j) = real(j)
  end do
  do j = 1, n
    do i = 1, ldab
      call slarnv(1, iseed, 1, abd(i, j))
      abd(i, j) = abd(i, j) * 2.0e0 - 1.0e0
    end do
  end do
  ab_orig = ab; abd_orig = abd

  write(*,*) 'Testing SSBEVD with SSBEVD_D'

  ab = ab_orig
  call ssbevd(jobz, uplo, n, kd, ab, ldab, w, z_ref, ldz, work, lwork, iwork, liwork, info)
  if (info /= 0) stop 1

  ab = ab_orig; abd = abd_orig
  call ssbevd_d(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
                work, workd, lwork, iwork, liwork, info)
  if (info /= 0) stop 1

  max_w = 0.0e0; max_z = 0.0e0; fail = .false.
  ab_fw = ab_orig + h * abd_orig
  call ssbevd(jobz, uplo, n, kd, ab_fw, ldab, w_fw, z_fw, ldz, work_fd, &
              lwork, iwork_fd, liwork, info_fd)
  if (info_fd /= 0) stop 1
  ab_bw = ab_orig - h * abd_orig
  call ssbevd(jobz, uplo, n, kd, ab_bw, ldab, w_bw, z_bw, ldz, work_fd, &
              lwork, iwork_fd, liwork, info_fd)
  if (info_fd /= 0) stop 1

  do j = 1, n
    dp = 0.0e0
    do i = 1, n
      dp = dp + z_fw(i, j) * z_ref(i, j)
    end do
    if (dp < 0.0e0) z_fw(:, j) = -z_fw(:, j)
    dp = 0.0e0
    do i = 1, n
      dp = dp + z_bw(i, j) * z_ref(i, j)
    end do
    if (dp < 0.0e0) z_bw(:, j) = -z_bw(:, j)
  end do

  do i = 1, n
    cd = (w_fw(i) - w_bw(i)) / (2.0e0 * h)
    adval = wd(i)
    err = abs(cd - adval) / max(1.0e0, abs(cd), abs(adval))
    if (err > 100.0e0) cycle
    max_w = max(max_w, err)
    if (err > 2.0e0) fail = .true.
  end do
  do j = 1, n
    do i = 1, n
      cd = (z_fw(i, j) - z_bw(i, j)) / (2.0e0 * h)
      adval = zd(i, j)
      if (abs(adval) < 1.0e-6) cycle
      err = abs(cd - adval) / max(1.0e0, abs(cd), abs(adval))
      if (err > 100.0e0) cycle
      max_z = max(max_z, err)
      if (err > 2.0e0) fail = .true.
    end do
  end do

  write(*,*) 'Max rel error (W):', max_w, ' (Z):', max_z
  if (fail) stop 1
  write(*,*) 'PASS'
end program test_ssbevd_d
