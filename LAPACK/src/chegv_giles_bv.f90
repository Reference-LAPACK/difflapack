!  CHEGV_BV: Vector reverse for CHEGV (ITYPE=1, JOBZ=V).
!  =====================================================================
SUBROUTINE CHEGV_BV(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, z, zd, ldz, &
     work, workd, lwork, info, ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, lda, ldb, ldz, lwork, n, ndir
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: a(lda, *)
  COMPLEX, INTENT(OUT) :: ad(ndir, n, lda)
  COMPLEX, INTENT(IN) :: b(ldb, *)
  COMPLEX, INTENT(OUT) :: bd(ndir, n, ldb)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ndir, n, ldz)
  COMPLEX :: work(lwork), workd(ndir, lwork)
  REAL :: rwork(max(1, 3 * n - 2))

  LOGICAL :: LSAME
  EXTERNAL :: CHEGV, CHEMM_EIG_GEN_GILES_REVERSE_CORE, LSAME, CLACPY

  COMPLEX, ALLOCATABLE :: alocal(:, :), blocal(:, :)
  INTEGER :: i, j, idir, info_core

  info = 0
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
  DEALLOCATE(alocal, blocal)

  DO idir = 1, ndir
    CALL CHEMM_EIG_GEN_GILES_REVERSE_CORE(n, uplo, w, wd(idir, 1), z, zd(idir, 1, 1), &
         ldz, ad(idir, 1, 1), lda, bd(idir, 1, 1), ldb, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
  END DO

END SUBROUTINE CHEGV_BV
