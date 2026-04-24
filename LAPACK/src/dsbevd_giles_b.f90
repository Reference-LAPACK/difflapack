! DSBEVD_B: reverse-mode adjoint for DSBEVD (symmetric banded, divide-and-conquer).
! Supported: JOBZ='V' only (full spectrum). Computes ABD (banded adjoint of AB).
! Saves/restores AB around DSBEVD (LAPACK destroys band storage in place).
SUBROUTINE DSBEVD_B(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, work, workd, lwork, iwork, liwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, kd, ldab, ldz, lwork, liwork
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, *)
  DOUBLE PRECISION, INTENT(OUT) :: abd(ldab, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: wd(*), zd(ldz, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)
  INTEGER, INTENT(INOUT) :: iwork(*)

  LOGICAL :: LSAME
  EXTERNAL :: DSBEVD, DSYMM_EIG_GILES_REVERSE_CORE, LSAME

  DOUBLE PRECISION, ALLOCATABLE :: abar(:, :), ab_save(:, :)
  INTEGER :: i, j, info_core

  info = 0
  abd(:, 1:n) = 0.0d0

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  ALLOCATE(ab_save(ldab, n))
  ab_save(1:ldab, 1:n) = ab(1:ldab, 1:n)
  CALL DSBEVD(jobz, uplo, n, kd, ab, ldab, w, z, ldz, work, lwork, iwork, liwork, info)
  IF (info /= 0) THEN
    ab(1:ldab, 1:n) = ab_save(1:ldab, 1:n)
    DEALLOCATE(ab_save)
    RETURN
  END IF

  ALLOCATE(abar(n, n))
  abar = 0.0d0
  CALL DSYMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, abar, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
    ab(1:ldab, 1:n) = ab_save(1:ldab, 1:n)
    DEALLOCATE(abar)
    DEALLOCATE(ab_save)
    RETURN
  END IF

  abd(:, 1:n) = 0.0d0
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
END SUBROUTINE DSBEVD_B

