!  SSYGVD_BV: Vector reverse for SSYGVD (ITYPE=1, JOBZ=V).
!  =====================================================================
SUBROUTINE SSYGVD_BV(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, z, zd, ldz, &
     work, workd, lwork, iwork, liwork, info, ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, lda, ldb, ldz, lwork, liwork, ndir
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: a(lda, *), b(ldb, *)
  REAL, INTENT(OUT) :: ad(ndir, lda, n), bd(ndir, ldb, n)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  REAL, INTENT(OUT) :: z(ldz, *)
  REAL, INTENT(IN) :: zd(ndir, ldz, n)
  REAL :: work(lwork), workd(ndir, lwork)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  EXTERNAL :: SSYGVD, SSYMM_EIG_GEN_GILES_REVERSE_CORE, LSAME
  REAL, ALLOCATABLE :: alocal(:, :), blocal(:, :)
  INTEGER :: i, j, idir, info_core

  info = 0
  IF (itype /= 1) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -2
    RETURN
  END IF
  ALLOCATE(alocal(n, n), blocal(n, n))
  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = 1, n
        IF (i >= j) THEN
          alocal(i, j) = a(i, j)
          blocal(i, j) = b(i, j)
        ELSE
          alocal(i, j) = a(j, i)
          blocal(i, j) = b(j, i)
        END IF
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = 1, n
        IF (i <= j) THEN
          alocal(i, j) = a(i, j)
          blocal(i, j) = b(i, j)
        ELSE
          alocal(i, j) = a(j, i)
          blocal(i, j) = b(j, i)
        END IF
      END DO
    END DO
  END IF
  CALL SSYGVD(itype, jobz, uplo, n, alocal, n, blocal, n, w, work, lwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal, blocal)
    RETURN
  END IF
  DO j = 1, n
    DO i = 1, n
      z(i, j) = alocal(i, j)
    END DO
  END DO
  DEALLOCATE(alocal, blocal)

  DO idir = 1, ndir
    CALL SSYMM_EIG_GEN_GILES_REVERSE_CORE(n, uplo, w, wd(idir, 1), z, zd(idir, 1, 1), &
         ldz, ad(idir, 1, 1), lda, bd(idir, 1, 1), ldb, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
  END DO

END SUBROUTINE SSYGVD_BV
