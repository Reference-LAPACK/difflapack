! CHPGVD_B: reverse-mode adjoint for CHPGVD (generalized Hermitian packed, DC).
! Supported: ITYPE=1, JOBZ='V'. Computes APBAR and BPBAR (packed adjoints of AP and BP).
SUBROUTINE CHPGVD_B(itype, jobz, uplo, n, ap, apbar, bp, bpbar, w, wd, z, zd, ldz, &
                    work, workd, lwork, rwork, lrwork, iwork, liwork, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, n, ldz, lwork, lrwork, liwork
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info

  COMPLEX, INTENT(INOUT) :: ap(*), bp(*)
  COMPLEX, INTENT(OUT) :: apbar(*), bpbar(*)
  REAL, INTENT(OUT) :: w(*)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  REAL, INTENT(IN) :: wd(*)
  COMPLEX, INTENT(IN) :: zd(ldz, *)
  COMPLEX, INTENT(INOUT) :: work(*), workd(*)
  REAL, INTENT(INOUT) :: rwork(*)
  INTEGER, INTENT(INOUT) :: iwork(*)

  LOGICAL :: LSAME
  EXTERNAL :: CHPGVD, CHEMM_EIG_GEN_REVERSE_CORE, LSAME

  INTEGER :: np, i, j, k, info_core
  COMPLEX, ALLOCATABLE :: ap_local(:), bp_local(:)
  COMPLEX, ALLOCATABLE :: abar(:, :), bbar(:, :)

  info = 0
  np = n * (n + 1) / 2
  apbar(1:np) = (0.0E0, 0.0E0)
  bpbar(1:np) = (0.0E0, 0.0E0)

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

  CALL CHPGVD(itype, jobz, uplo, n, ap_local, bp_local, w, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(ap_local, bp_local)
    RETURN
  END IF

  ALLOCATE(abar(n, n), bbar(n, n))
  abar = (0.0E0, 0.0E0)
  bbar = (0.0E0, 0.0E0)
  CALL CHEMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, abar, n, bbar, n, info_core)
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
END SUBROUTINE CHPGVD_B
