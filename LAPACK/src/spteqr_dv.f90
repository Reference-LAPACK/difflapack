!  SPTEQR_DV: Vector forward mode — SPTEQR_D for each tangent direction.
!  Restores tridiagonal (d,e) before each SPTEQR_D.
!  COMPZ='I': Z reset to identity each direction (eigenvectors of tridiagonal).
!  COMPZ='V': Z restored from entry snapshot each direction (Q from reduction to tridiagonal).
!
SUBROUTINE SPTEQR_DV(compz, n, d, dd, e, ed, z, zd, ldz, work, workd, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: compz
  INTEGER, INTENT(IN) :: ldz, n, ndir
  INTEGER, INTENT(OUT) :: info

  REAL, INTENT(INOUT) :: d(*), e(*)
  REAL, INTENT(INOUT) :: dd(ndir, n), ed(ndir, n-1)
  REAL, INTENT(INOUT) :: z(ldz, n), zd(ndir, n, ldz)
  REAL :: work(4*n), workd(ndir, 4*n)

  REAL, PARAMETER :: ONE = 1.0e0, ZERO = 0.0e0

  INTEGER :: idir, i, j
  REAL :: d0(n)
  REAL :: e0(max(1, n - 1))
  REAL :: dd_tmp(n), ed_tmp(max(1, n - 1))
  REAL, DIMENSION(:, :), ALLOCATABLE :: z_save, zd_tmp
  REAL :: workd_tmp(4*n)
  LOGICAL, EXTERNAL :: LSAME

  EXTERNAL :: SPTEQR_D, SLACPY

  info = 0
  IF (n <= 0) RETURN

  d0(1:n) = d(1:n)
  IF (n > 1) e0(1:n-1) = e(1:n-1)

  IF (LSAME(compz, 'V')) THEN
    ALLOCATE(z_save(ldz, n))
    CALL SLACPY('A', ldz, n, z, ldz, z_save, ldz)
  END IF
  ALLOCATE(zd_tmp(n, ldz))

  DO idir = 1, ndir
    d(1:n) = d0
    IF (n > 1) e(1:n-1) = e0
    dd_tmp(1:n) = dd(idir, 1:n)
    IF (n > 1) ed_tmp(1:n-1) = ed(idir, 1:n-1)
    IF (LSAME(compz, 'I')) THEN
      DO j = 1, n
        DO i = 1, ldz
          z(i, j) = ZERO
        END DO
        z(j, j) = ONE
      END DO
    ELSE IF (LSAME(compz, 'V')) THEN
      CALL SLACPY('A', ldz, n, z_save, ldz, z, ldz)
    END IF
    workd_tmp(1:4*n) = workd(idir, 1:4*n)
    CALL SPTEQR_D(compz, n, d, dd_tmp, e, ed_tmp, z, zd_tmp, &
                  ldz, work, workd_tmp, info)
    IF (INFO /= 0) THEN
      IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
      DEALLOCATE(zd_tmp)
      RETURN
    END IF
    DO j = 1, ldz
      DO i = 1, n
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
    dd(idir, 1:n) = dd_tmp(1:n)
  END DO

  IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
  DEALLOCATE(zd_tmp)

END SUBROUTINE SPTEQR_DV
