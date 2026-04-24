! CHEGV_B: reverse-mode adjoint for CHEGV, ITYPE = 1, full spectrum, JOBZ = 'V'.
SUBROUTINE CHEGV_B(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, z, zd, ldz, &
    work, workd, lwork, rwork, rworkd, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, lda, ldb, ldz, lwork, n
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: a(lda, *)
  COMPLEX, INTENT(OUT) :: ad(lda, *)
  COMPLEX, INTENT(IN) :: b(ldb, *)
  COMPLEX, INTENT(OUT) :: bd(ldb, *)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(*)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ldz, *)
  COMPLEX, INTENT(INOUT) :: work(*), workd(*)
  REAL, INTENT(INOUT) :: rwork(*), rworkd(*)

  LOGICAL :: LSAME
  EXTERNAL :: CHEGV, CHEMM_EIG_GEN_GILES_REVERSE_CORE, LSAME, CLACPY

  COMPLEX, ALLOCATABLE :: alocal(:, :), blocal(:, :)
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
          alocal(i, j) = CONJG(a(j, i))
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, n
        IF (i <= j) THEN
          alocal(i, j) = a(i, j)
        ELSE
          alocal(i, j) = CONJG(a(j, i))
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
          blocal(i, j) = CONJG(b(j, i))
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, n
        IF (i <= j) THEN
          blocal(i, j) = b(i, j)
        ELSE
          blocal(i, j) = CONJG(b(j, i))
        END IF
      END DO
    END DO
  END IF

  CALL CHEGV(itype, jobz, uplo, n, alocal, n, blocal, n, w, work, lwork, rwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal, blocal)
    RETURN
  END IF

  CALL CLACPY('A', n, n, alocal, n, z, ldz)

  CALL CHEMM_EIG_GEN_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, bd, ldb, info_core)

  DEALLOCATE(alocal, blocal)
END SUBROUTINE CHEGV_B
