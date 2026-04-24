!  DSYGVX_BV: Vector reverse for DSYGVX (ITYPE=1, JOBZ=V, RANGE=A, M=N).
!  =====================================================================
SUBROUTINE DSYGVX_BV(itype, jobz, range, uplo, n, a, ad, lda, b, bd, ldb, vl, vu, il, iu, abstol, m, w, &
     wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info, ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, lda, ldb, il, iu, ldz, lwork, ndir
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  INTEGER, INTENT(OUT) :: m, info
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *), b(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: ad(ndir, n, lda), bd(ndir, n, ldb)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(lwork), workd(ndir, lwork)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  EXTERNAL :: DSYGVX, DSYMM_EIG_GEN_GILES_REVERSE_CORE, LSAME
  DOUBLE PRECISION, ALLOCATABLE :: alocal(:, :), blocal(:, :)
  INTEGER :: i, j, idir, info_core

  info = 0
  m = 0
  IF (itype /= 1) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -2
    RETURN
  END IF
  IF (.NOT. LSAME(range, 'A')) THEN
    info = -3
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

  CALL DSYGVX(itype, jobz, range, uplo, n, alocal, n, blocal, n, vl, vu, il, iu, abstol, m, w, z, ldz, &
       work, lwork, iwork, ifail, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal, blocal)
    RETURN
  END IF
  IF (m /= n) THEN
    info = -17
    DEALLOCATE(alocal, blocal)
    RETURN
  END IF
  DEALLOCATE(alocal, blocal)

  DO idir = 1, ndir
    CALL DSYMM_EIG_GEN_GILES_REVERSE_CORE(n, uplo, w, wd(idir, 1), z, zd(idir, 1, 1), &
         ldz, ad(idir, 1, 1), lda, bd(idir, 1, 1), ldb, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
  END DO

END SUBROUTINE DSYGVX_BV
