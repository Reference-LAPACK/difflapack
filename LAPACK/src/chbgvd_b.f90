! CHBGVD_B: reverse-mode adjoint for CHBGV (generalized Hermitian banded).
! Supported: JOBZ='V', full spectrum; eigenvalue-only supported in tests by setting ZD=0.
! Computes ABD and BBD (banded adjoints of AB and BB).
! Saves/restores AB/BB around CHBGV (LAPACK destroys band storage in place).
SUBROUTINE CHBGVD_B(jobz, uplo, n, ka, kb, ab, abd, ldab, bb, bbd, ldbb, &
                   w, wd, z, zd, ldz, work, workd, rwork, rworkd, lwork, lrwork, iwork, liwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, ka, kb, ldab, ldbb, ldz, lwork, lrwork, liwork

  COMPLEX, INTENT(INOUT) :: ab(ldab, *), bb(ldbb, *)
  COMPLEX, INTENT(OUT) :: abd(ldab, *), bbd(ldbb, *)

  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(*)

  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ldz, *)

  COMPLEX, INTENT(INOUT) :: work(*), workd(*)
  REAL, INTENT(INOUT) :: rwork(*), rworkd(*)
  INTEGER, INTENT(INOUT) :: iwork(*)

  INTEGER, INTENT(OUT) :: info

  LOGICAL :: LSAME
  EXTERNAL :: CHBGVD, CHEMM_EIG_GEN_REVERSE_CORE, LSAME

  COMPLEX, ALLOCATABLE :: ad_full(:, :), bd_full(:, :)
  COMPLEX, ALLOCATABLE :: ab_save(:, :), bb_save(:, :)
  INTEGER :: info_core
  INTEGER :: kd
  INTEGER :: i, j

  info = 0
  abd(1:ldab, 1:n) = (0.0E0, 0.0E0)
  bbd(1:ldbb, 1:n) = (0.0E0, 0.0E0)

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. (LSAME(uplo, 'L') .OR. LSAME(uplo, 'U'))) THEN
    info = -2
    RETURN
  END IF
  IF (ka /= kb) THEN
    info = -3
    RETURN
  END IF

  kd = ka

  ALLOCATE(ab_save(ldab, n), bb_save(ldbb, n))
  ab_save(1:ldab, 1:n) = ab(1:ldab, 1:n)
  bb_save(1:ldbb, 1:n) = bb(1:ldbb, 1:n)
  CALL CHBGVD(jobz, uplo, n, ka, kb, ab, ldab, bb, ldbb, w, z, ldz, work, lwork, rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) THEN
    ab(1:ldab, 1:n) = ab_save(1:ldab, 1:n)
    bb(1:ldbb, 1:n) = bb_save(1:ldbb, 1:n)
    DEALLOCATE(ab_save, bb_save)
    RETURN
  END IF

  ALLOCATE(ad_full(n, n), bd_full(n, n))
  ad_full = (0.0E0, 0.0E0)
  bd_full = (0.0E0, 0.0E0)

  CALL CHEMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad_full, n, bd_full, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
    ab(1:ldab, 1:n) = ab_save(1:ldab, 1:n)
    bb(1:ldbb, 1:n) = bb_save(1:ldbb, 1:n)
    DEALLOCATE(ad_full, bd_full)
    DEALLOCATE(ab_save, bb_save)
    RETURN
  END IF

  ! Pack dense adjoints into banded storage (only specified triangle).
  abd(1:ldab, 1:n) = (0.0E0, 0.0E0)
  bbd(1:ldbb, 1:n) = (0.0E0, 0.0E0)
  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = j, MIN(n, j + kd)
        abd(1 + i - j, j) = ad_full(i, j)
        bbd(1 + i - j, j) = bd_full(i, j)
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = MAX(1, j - kd), j
        abd(kd + 1 + i - j, j) = ad_full(i, j)
        bbd(kd + 1 + i - j, j) = bd_full(i, j)
      END DO
    END DO
  END IF

  DEALLOCATE(ad_full, bd_full)
  ab(1:ldab, 1:n) = ab_save(1:ldab, 1:n)
  bb(1:ldbb, 1:n) = bb_save(1:ldbb, 1:n)
  DEALLOCATE(ab_save, bb_save)
END SUBROUTINE CHBGVD_B

