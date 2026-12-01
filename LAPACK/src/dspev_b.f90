! DSPEV_B: reverse-mode adjoint for DSPEV (symmetric packed).
! Supported: JOBZ='V' only. Computes APBAR (packed adjoint of AP).
SUBROUTINE DSPEV_B(jobz, uplo, n, ap, apbar, w, wd, z, zd, ldz, work, workd, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, ldz
  INTEGER, INTENT(OUT) :: info

  DOUBLE PRECISION, INTENT(INOUT) :: ap(*)
  DOUBLE PRECISION, INTENT(OUT) :: apbar(*)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: wd(*), zd(ldz, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)

  LOGICAL :: LSAME
  EXTERNAL :: DSPEV, DSYMM_EIG_REVERSE_CORE, LSAME

  INTEGER :: np, i, j, k, info_core
  DOUBLE PRECISION, ALLOCATABLE :: abar(:, :), ap_save(:)

  info = 0
  np = n * (n + 1) / 2
  apbar(1:np) = 0.0d0

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  ALLOCATE(ap_save(np))
  ap_save(1:np) = ap(1:np)
  CALL DSPEV(jobz, uplo, n, ap, w, z, ldz, work, info)
  IF (info /= 0) THEN
    ap(1:np) = ap_save(1:np)
    DEALLOCATE(ap_save)
    RETURN
  END IF

  ALLOCATE(abar(n, n))
  abar = 0.0d0
  CALL DSYMM_EIG_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, abar, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
    ap(1:np) = ap_save(1:np)
    DEALLOCATE(abar, ap_save)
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
  ap(1:np) = ap_save(1:np)
  DEALLOCATE(ap_save)
END SUBROUTINE DSPEV_B
