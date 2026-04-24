! SSPGVD_B: reverse-mode adjoint for SSPGVD (generalized symmetric packed, DC, single precision).
! Supported: ITYPE=1, JOBZ='V'. Computes APBAR and BPBAR.
SUBROUTINE SSPGVD_B(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w, wd, z, zd, ldz, &
                    work, workd, lwork, iwork, liwork, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, n, ldz, lwork, liwork
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info

  REAL, INTENT(INOUT) :: ap(*), bp(*)
  REAL, INTENT(OUT) :: apbar(*), bpbar(*)
  REAL, INTENT(OUT) :: w(*), z(ldz, *)
  REAL, INTENT(IN) :: wd(*), zd(ldz, *)
  REAL, INTENT(INOUT) :: work(*), workd(*)
  INTEGER, INTENT(INOUT) :: iwork(*)

  LOGICAL :: LSAME
  EXTERNAL :: SSPGVD, SSYMM_EIG_GEN_GILES_REVERSE_CORE, LSAME

  INTEGER :: np, i, j, k, info_core
  REAL, ALLOCATABLE :: ap_local(:), bp_local(:)
  REAL, ALLOCATABLE :: abar(:, :), bbar(:, :)

  info = 0
  np = n * (n + 1) / 2
  apbar(1:np) = 0.0e0
  bpbar(1:np) = 0.0e0

  IF (itype /= 1) THEN
    info = -3
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  ALLOCATE(ap_local(np), bp_local(np))
  DO k = 1, np
    ap_local(k) = ap(k)
    bp_local(k) = bp(k)
  END DO

  CALL SSPGVD(itype, jobz, uplo, n, ap_local, bp_local, w, z, ldz, work, lwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ap_local, bp_local)
    RETURN
  END IF

  ALLOCATE(abar(n, n), bbar(n, n))
  abar = 0.0e0
  bbar = 0.0e0
  CALL SSYMM_EIG_GEN_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, abar, n, bbar, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
    DEALLOCATE(ap_local, bp_local, abar, bbar)
    RETURN
  END IF

  k = 1
  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, n
      DO i = 1, j
        apbar(k) = abar(i, j)
        bpbar(k) = bbar(i, j)
        k = k + 1
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = j, n
        apbar(k) = abar(i, j)
        bpbar(k) = bbar(i, j)
        k = k + 1
      END DO
    END DO
  END IF

  DEALLOCATE(ap_local, bp_local, abar, bbar)
END SUBROUTINE SSPGVD_B

