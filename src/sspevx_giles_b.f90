! SSPEVX_B: reverse-mode adjoint for SSPEVX (symmetric packed expert driver).
! Supported: JOBZ='V', RANGE='A' only (full spectrum). Computes APBAR (packed adjoint of AP).
SUBROUTINE SSPEVX_B(jobz, range, uplo, n, ap, apbar, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, iwork, ifail, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, il, iu, ldz
  REAL, INTENT(IN) :: vl, vu, abstol
  INTEGER, INTENT(OUT) :: m, info

  REAL, INTENT(INOUT) :: ap(*)
  REAL, INTENT(OUT) :: apbar(*)
  REAL, INTENT(OUT) :: w(*), z(ldz, *)
  REAL, INTENT(IN) :: wd(*), zd(ldz, *)
  REAL, INTENT(INOUT) :: work(*), workd(*)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)

  LOGICAL :: LSAME
  EXTERNAL :: SSPEVX, SSYMM_EIG_GILES_REVERSE_CORE, LSAME

  INTEGER :: np, i, j, k, info_core
  REAL, ALLOCATABLE :: abar(:, :)

  info = 0
  m = 0
  np = n * (n + 1) / 2
  apbar(1:np) = 0.0e0

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. LSAME(range, 'A')) THEN
    info = -2
    RETURN
  END IF

  CALL SSPEVX(jobz, range, uplo, n, ap, vl, vu, il, iu, abstol, m, w, z, ldz, work, iwork, ifail, info)
  IF (info /= 0) RETURN
  IF (m /= n) THEN
    info = -3
    RETURN
  END IF

  ALLOCATE(abar(n, n))
  abar = 0.0e0
  CALL SSYMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, abar, n, info_core)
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
END SUBROUTINE SSPEVX_B

