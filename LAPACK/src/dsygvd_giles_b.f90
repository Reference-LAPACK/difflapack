SUBROUTINE DSYGVD_B(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, z, zd, ldz, &
                    work, workd, lwork, iwork, liwork, info)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, lda, ldb, ldz, lwork, liwork
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(IN) :: a(lda,*), b(ldb,*), wd(*), zd(ldz,*)
  DOUBLE PRECISION, INTENT(OUT) :: ad(lda,*), bd(ldb,*), w(*), z(ldz,*)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)
  INTEGER, INTENT(INOUT) :: iwork(*)
  LOGICAL :: LSAME
  EXTERNAL :: DSYGVD, DSYMM_EIG_GEN_GILES_REVERSE_CORE, LSAME
  DOUBLE PRECISION, ALLOCATABLE :: alocal(:,:), blocal(:,:)
  INTEGER :: i, j, info_core

  info = 0
  IF (itype /= 1) THEN; info = -1; RETURN; END IF
  IF (.NOT. LSAME(jobz,'V')) THEN; info = -2; RETURN; END IF
  ALLOCATE(alocal(n,n), blocal(n,n))
  IF (LSAME(uplo,'L')) THEN
    DO j=1,n; DO i=1,n
      IF (i>=j) THEN; alocal(i,j)=a(i,j); blocal(i,j)=b(i,j)
      ELSE; alocal(i,j)=a(j,i); blocal(i,j)=b(j,i); END IF
    END DO; END DO
  ELSE
    DO j=1,n; DO i=1,n
      IF (i<=j) THEN; alocal(i,j)=a(i,j); blocal(i,j)=b(i,j)
      ELSE; alocal(i,j)=a(j,i); blocal(i,j)=b(j,i); END IF
    END DO; END DO
  END IF
  CALL DSYGVD(itype, jobz, uplo, n, alocal, n, blocal, n, w, work, lwork, iwork, liwork, info)
  IF (info /= 0) THEN; DEALLOCATE(alocal,blocal); RETURN; END IF
  DO j = 1, n
    DO i = 1, n
      z(i, j) = alocal(i, j)
    END DO
  END DO
  CALL DSYMM_EIG_GEN_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, ad, lda, bd, ldb, info_core)
  IF (info_core /= 0) info = info_core
  DEALLOCATE(alocal,blocal)
END SUBROUTINE DSYGVD_B

