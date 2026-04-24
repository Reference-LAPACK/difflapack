! DSYGV_B: reverse-mode adjoint for DSYGV, ITYPE = 1 (A x = lambda B x), full spectrum, JOBZ = 'V'.
! B must be positive definite on entry (same as LAPACK). Workspace workd is unused (kept for API symmetry).
SUBROUTINE DSYGV_B(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, z, zd, ldz, work, workd, lwork, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, lda, ldb, ldz, lwork, n
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(IN) :: b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: bd(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(*)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: zd(ldz, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)

  LOGICAL :: LSAME
  EXTERNAL :: DSYGV, DSYMM_EIG_GEN_GILES_REVERSE_CORE, LSAME, DLACPY

  DOUBLE PRECISION, ALLOCATABLE :: alocal(:, :), blocal(:, :)
  INTEGER :: i, j, info_core

  IF (itype /= 1) THEN
    info = -3
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  ALLOCATE(alocal(n, n), blocal(n, n))

  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = 1, n
        IF (i >= j) THEN
          alocal(i, j) = a(i, j)
        ELSE
          alocal(i, j) = a(j, i)
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, n
        IF (i <= j) THEN
          alocal(i, j) = a(i, j)
        ELSE
          alocal(i, j) = a(j, i)
        END IF
      END DO
    END DO
  END IF

  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = 1, n
        IF (i >= j) THEN
          blocal(i, j) = b(i, j)
        ELSE
          blocal(i, j) = b(j, i)
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, n
        IF (i <= j) THEN
          blocal(i, j) = b(i, j)
        ELSE
          blocal(i, j) = b(j, i)
        END IF
      END DO
    END DO
  END IF

  CALL DSYGV(itype, jobz, uplo, n, alocal, n, blocal, n, w, work, lwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal, blocal)
    RETURN
  END IF

  CALL DLACPY('A', n, n, alocal, n, z, ldz)

  CALL DSYMM_EIG_GEN_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, bd, ldb, info_core)

  DEALLOCATE(alocal, blocal)
END SUBROUTINE DSYGV_B
