! CHBEVD_B: reverse-mode adjoint for DSBEV (Hermitian banded).
! Supported: JOBZ='V' only.
! Saves/restores AB around DSBEV (LAPACK destroys band storage in place).
SUBROUTINE CHBEVD_B(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, kd, ldab, ldz, lwork, lrwork, liwork
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: ab(ldab, *)
  COMPLEX, INTENT(OUT) :: abd(ldab, *)
  REAL, INTENT(OUT) :: w(*)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  REAL, INTENT(IN) :: wd(*)
  COMPLEX, INTENT(IN) :: zd(ldz, *)
  COMPLEX, INTENT(INOUT) :: work(*), workd(*)
  REAL, INTENT(INOUT) :: rwork(lrwork), rworkd(lrwork)
  INTEGER :: iwork(liwork)

  LOGICAL :: LSAME
  EXTERNAL :: CHBEVD, CHEMM_EIG_REVERSE_CORE, LSAME

  COMPLEX, ALLOCATABLE :: abar(:, :), ab_save(:, :)
  INTEGER :: i, j, info_core

  info = 0
  abd(:, 1:n) = (0.0E0, 0.0E0)

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  ALLOCATE(ab_save(ldab, n))
  ab_save(1:ldab, 1:n) = ab(1:ldab, 1:n)
  CALL CHBEVD(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) THEN
    ab(1:ldab, 1:n) = ab_save(1:ldab, 1:n)
    DEALLOCATE(ab_save)
    RETURN
  END IF

  ALLOCATE(abar(n, n))
  abar = (0.0E0, 0.0E0)
  CALL CHEMM_EIG_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, abar, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
    ab(1:ldab, 1:n) = ab_save(1:ldab, 1:n)
    DEALLOCATE(abar)
    DEALLOCATE(ab_save)
    RETURN
  END IF

  abd(:, 1:n) = (0.0E0, 0.0E0)
  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = j, MIN(n, j + kd)
        abd(1 + i - j, j) = abar(i, j)
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = MAX(1, j - kd), j
        abd(kd + 1 + i - j, j) = abar(i, j)
      END DO
    END DO
  END IF

  DEALLOCATE(abar)
  ab(1:ldab, 1:n) = ab_save(1:ldab, 1:n)
  DEALLOCATE(ab_save)
END SUBROUTINE CHBEVD_B

