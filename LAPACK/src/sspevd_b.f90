! SSPEVD_B: reverse-mode adjoint for SSPEVD (symmetric packed, divide-and-conquer).
SUBROUTINE SSPEVD_B(jobz, uplo, n, ap, apbar, w, wd, z, zd, ldz, work, workd, lwork, iwork, liwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, ldz, lwork, liwork
  INTEGER, INTENT(OUT) :: info

  REAL, INTENT(INOUT) :: ap(*)
  REAL, INTENT(OUT) :: apbar(*)
  REAL, INTENT(OUT) :: w(*), z(ldz, *)
  REAL, INTENT(IN) :: wd(*), zd(ldz, *)
  REAL, INTENT(INOUT) :: work(lwork), workd(lwork)
  INTEGER, INTENT(INOUT) :: iwork(liwork)

  LOGICAL :: LSAME
  EXTERNAL :: SSPEVD, SSYMM_EIG_REVERSE_CORE, LSAME

  INTEGER :: np, i, j, k, info_core
  REAL, ALLOCATABLE :: abar(:, :), ap_save(:)

  info = 0
  np = n * (n + 1) / 2
  apbar(1:np) = 0.0e0

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  ALLOCATE(ap_save(np))
  ap_save(1:np) = ap(1:np)
  CALL SSPEVD(jobz, uplo, n, ap, w, z, ldz, work, lwork, iwork, liwork, info)
  IF (info /= 0) THEN
    ap(1:np) = ap_save(1:np)
    DEALLOCATE(ap_save)
    RETURN
  END IF

  ALLOCATE(abar(n, n))
  abar = 0.0e0
  CALL SSYMM_EIG_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, abar, n, info_core)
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
END SUBROUTINE SSPEVD_B
