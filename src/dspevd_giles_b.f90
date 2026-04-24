! DSPEVD_B: reverse-mode adjoint for DSPEVD (symmetric packed, divide-and-conquer).
! Supported: JOBZ='V' only (full spectrum). Computes APBAR (packed adjoint of AP).
SUBROUTINE DSPEVD_B(jobz, uplo, n, ap, apbar, w, wd, z, zd, ldz, work, workd, lwork, iwork, liwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, ldz, lwork, liwork
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: ap(*)
  DOUBLE PRECISION, INTENT(OUT) :: apbar(*)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: wd(*), zd(ldz, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)
  INTEGER, INTENT(INOUT) :: iwork(*)

  LOGICAL :: LSAME
  EXTERNAL :: DSPEVD, DSYMM_EIG_GILES_REVERSE_CORE, LSAME

  DOUBLE PRECISION, ALLOCATABLE :: abar(:, :)
  INTEGER :: i, j, k, info_core

  info = 0
  apbar(1:(n*(n+1))/2) = 0.0d0

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  CALL DSPEVD(jobz, uplo, n, ap, w, z, ldz, work, lwork, iwork, liwork, info)
  IF (info /= 0) RETURN

  ALLOCATE(abar(n, n))
  abar = 0.0d0
  CALL DSYMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, abar, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
    DEALLOCATE(abar)
    RETURN
  END IF

  k = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, n
      DO i = 1, j
        apbar(k) = abar(i, j)
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = j, n
        apbar(k) = abar(i, j)
        k = k + 1
      END DO
    END DO
  END IF

  DEALLOCATE(abar)
END SUBROUTINE DSPEVD_B

