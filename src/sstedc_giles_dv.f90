!  SSTEDC_DV: vector-direction forward mode for SSTEDC.
!  Restores (d,e) before each SSTEDC_D.
!  COMPZ='I': Z reset to identity each direction (eigenvectors of tridiagonal).
!  COMPZ='V': Z restored from entry snapshot each direction (Q from reduction to tridiagonal).
!
!  =====================================================================
SUBROUTINE SSTEDC_DV(compz, n, d, dd, e, ed, z, zd, ldz, work, workd, lwork, &
     iwork, liwork, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: compz
  INTEGER, INTENT(IN) :: ldz, lwork, liwork, n, ndir
  INTEGER, INTENT(OUT) :: info

  REAL, INTENT(INOUT) :: d(*), e(*)
  REAL, INTENT(INOUT) :: dd(ndir, n), ed(ndir, n-1)
  REAL, INTENT(INOUT) :: z(ldz, n), zd(ndir, n, ldz)
  REAL :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*)

  REAL, PARAMETER :: ONE = 1.0e0, ZERO = 0.0e0

  INTEGER :: idir, i, j
  REAL :: d0(n), e0(max(1, n - 1))
  REAL, DIMENSION(:, :), ALLOCATABLE :: z_save
  LOGICAL, EXTERNAL :: LSAME

  EXTERNAL :: SSTEDC_D, SLACPY

  IF (n <= 0) THEN
    info = 0
    RETURN
  END IF

  d0(1:n) = d(1:n)
  IF (n > 1) e0(1:n-1) = e(1:n-1)

  IF (LSAME(compz, 'V')) THEN
    ALLOCATE(z_save(ldz, n))
    CALL SLACPY('A', ldz, n, z, ldz, z_save, ldz)
  END IF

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
      CALL SLACPY('A', ldz, n, z_save, ldz, z, ldz)
    END IF
    CALL SSTEDC_D(compz, n, d, dd(1, 1), e, ed(1, 1), z, zd(1, 1, 1), ldz, &
         work, workd(1, 1), lwork, iwork, liwork, info)
    IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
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
      CALL SLACPY('A', ldz, n, z_save, ldz, z, ldz)
    END IF
    CALL SSTEDC_D(compz, n, d, dd(idir, 1), e, ed(idir, 1), z, zd(idir, 1, 1), ldz, &
         work, workd(idir, 1), lwork, iwork, liwork, info)
    IF (info /= 0) THEN
      IF (ALLOCATED(z_save)) DEALLOCATE(z_save)
      RETURN
    END IF
  END DO

  IF (ALLOCATED(z_save)) DEALLOCATE(z_save)

END SUBROUTINE SSTEDC_DV
