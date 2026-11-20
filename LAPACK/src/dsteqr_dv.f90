!  DSTEQR_DV: vector-direction forward mode for DSTEQR (one primal path per direction).
!  Restores tridiagonal (d,e) before each DSTEQR_D.
!  COMPZ='I': Z reset to identity each direction (eigenvectors of tridiagonal).
!  COMPZ='V': Z restored from entry snapshot each direction (Q from reduction to tridiagonal).
!
!  =====================================================================
SUBROUTINE DSTEQR_DV(compz, n, d, dd, e, ed, z, zd, ldz, work, workd, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: compz
  INTEGER, INTENT(IN) :: ldz, n, ndir
  INTEGER, INTENT(OUT) :: info

  DOUBLE PRECISION, INTENT(INOUT) :: d(n), e(max(1, n - 1)), z(ldz, n)
  DOUBLE PRECISION, INTENT(INOUT) :: dd(ndir, n), ed(ndir, max(1, n - 1))
  DOUBLE PRECISION, INTENT(OUT) :: zd(ndir, ldz, n)
  DOUBLE PRECISION :: work(2*n), workd(ndir, 2*n)

  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

  INTEGER :: idir, i, j
  DOUBLE PRECISION :: d0(n), e0(max(1, n - 1))
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: z_save, zd_tmp
  DOUBLE PRECISION :: dd_tmp(n), ed_tmp(max(1, n - 1))
  DOUBLE PRECISION :: workd_tmp(2*n)
  LOGICAL, EXTERNAL :: LSAME

  EXTERNAL :: DSTEQR_D, DLACPY

  IF (n <= 0) THEN
    info = 0
    RETURN
  END IF

  d0(1:n) = d(1:n)
  IF (n > 1) e0(1:n-1) = e(1:n-1)

  IF (LSAME(compz, 'V')) THEN
    ALLOCATE(z_save(ldz, n))
    CALL DLACPY('A', ldz, n, z, ldz, z_save, ldz)
  END IF
  ALLOCATE(zd_tmp(ldz, n))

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
      CALL DLACPY('A', ldz, n, z_save, ldz, z, ldz)
    END IF
    workd_tmp(1:2*n) = workd(idir, 1:2*n)
    CALL DSTEQR_D(compz, n, d, dd_tmp, e, ed_tmp, z, zd_tmp, ldz, &
         work, workd_tmp, info)
    IF (info /= 0) THEN
      IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
      IF (ALLOCATED(zd_tmp)) DEALLOCATE(zd_tmp)
      RETURN
    END IF
    DO j = 1, n
      DO i = 1, ldz
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
    dd(idir, 1:n) = dd_tmp(1:n)
  END DO

  IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
  IF (ALLOCATED(zd_tmp)) DEALLOCATE(zd_tmp)

END SUBROUTINE DSTEQR_DV
