!  DSTEDC_DV: vector-direction forward mode for DSTEDC.
!  Restores (d,e) before each DSTEDC_D.
!  COMPZ='I': Z reset to identity each direction (eigenvectors of tridiagonal).
!  COMPZ='V': Z restored from entry snapshot each direction (Q from reduction to tridiagonal).
!
!  =====================================================================
SUBROUTINE DSTEDC_DV(compz, n, d, dd, e, ed, z, zd, ldz, work, workd, lwork, &
     iwork, liwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: compz
  INTEGER, INTENT(IN) :: ldz, lwork, liwork, n, ndir
  INTEGER, INTENT(OUT) :: info

  DOUBLE PRECISION, INTENT(INOUT) :: d(*), e(*)
  DOUBLE PRECISION, INTENT(INOUT) :: dd(ndir, n), ed(ndir, n-1)
  DOUBLE PRECISION, INTENT(INOUT) :: z(ldz, n), zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*)

  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

  INTEGER :: idir, i, j
  DOUBLE PRECISION :: d0(n), e0(max(1, n - 1))
  DOUBLE PRECISION :: dd_tmp(n), ed_tmp(max(1, n - 1))
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: z_save, zd_tmp
  LOGICAL, EXTERNAL :: LSAME

  EXTERNAL :: DSTEDC_D, DLACPY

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
  ALLOCATE(zd_tmp(n, ldz))

  IF (LWORK == -1 .OR. LIWORK == -1) THEN
    d(1:n) = d0
    IF (n > 1) e(1:n-1) = e0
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
    dd_tmp(1:n) = dd(1, 1:n)
    IF (n > 1) ed_tmp(1:n-1) = ed(1, 1:n-1)
    CALL DSTEDC_D(compz, n, d, dd_tmp, e, ed_tmp, z, zd_tmp, ldz, &
         work, workd(1, 1), lwork, iwork, liwork, info)
    dd(1, 1:n) = dd_tmp(1:n)
    IF (n > 1) ed(1, 1:n-1) = ed_tmp(1:n-1)
    DO j = 1, ldz
      DO i = 1, n
        zd(1, i, j) = zd_tmp(i, j)
      END DO
    END DO
    IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
    DEALLOCATE(zd_tmp)
    RETURN
  END IF

  DO idir = 1, ndir
    d(1:n) = d0
    IF (n > 1) e(1:n-1) = e0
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
    dd_tmp(1:n) = dd(idir, 1:n)
    IF (n > 1) ed_tmp(1:n-1) = ed(idir, 1:n-1)
    CALL DSTEDC_D(compz, n, d, dd_tmp, e, ed_tmp, z, zd_tmp, ldz, &
         work, workd(1, idir), lwork, iwork, liwork, info)
    IF (info /= 0) THEN
      IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
      DEALLOCATE(zd_tmp)
      RETURN
    END IF
    dd(idir, 1:n) = dd_tmp(1:n)
    IF (n > 1) ed(idir, 1:n-1) = ed_tmp(1:n-1)
    DO j = 1, ldz
      DO i = 1, n
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
  END DO

  IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
  DEALLOCATE(zd_tmp)

END SUBROUTINE DSTEDC_DV
