!  CHEEVD_BV: Vector reverse for CHEEVD.
!  =====================================================================
SUBROUTINE CHEEVD_BV(jobz, uplo, n, a, ad, lda, w, wd, z, zd, ldz, work, workd, &
     lwork, rwork, rworkd, lrwork, iwork, liwork, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: n, lda, ldz, lwork, lrwork, liwork, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: a(lda, *)
  COMPLEX, INTENT(OUT) :: ad(ndir, n, lda)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ndir, n, ldz)
  COMPLEX :: work(lwork), workd(ndir, lwork)
  REAL :: rwork(lrwork), rworkd(ndir, lrwork)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  COMPLEX, ALLOCATABLE :: alocal(:, :)
  INTEGER :: i, j, idir, info_core

  EXTERNAL :: CHEEVD, CHEMM_EIG_GILES_REVERSE_CORE, LSAME, CLACPY

  info = 0
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF

  ALLOCATE(alocal(n, n))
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

  CALL CHEEVD(jobz, uplo, n, alocal, n, w, work, lwork, rwork, lrwork, iwork, liwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal)
    RETURN
  END IF

  CALL CLACPY('A', n, n, alocal, n, z, ldz)
  DEALLOCATE(alocal)

  DO idir = 1, ndir
    CALL CHEMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd(idir, 1), z, zd(idir, 1, 1), &
         ldz, ad(idir, 1, 1), lda, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
  END DO

END SUBROUTINE CHEEVD_BV
