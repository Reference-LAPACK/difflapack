!  CHEGVX_BV: Vector reverse for CHEGVX (ITYPE=1, JOBZ=V, RANGE=A, M=N).
!  =====================================================================
SUBROUTINE CHEGVX_BV(itype, jobz, range, uplo, n, a, ad, lda, b, bd, ldb, vl, vu, il, iu, abstol, &
     m, w, wd, z, zd, ldz, work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, ifail, info, ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, n, lda, ldb, ldz, lwork, lrwork, liwork, il, iu, ndir
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  REAL, INTENT(IN) :: vl, vu, abstol
  INTEGER, INTENT(OUT) :: m, info
  COMPLEX, INTENT(IN) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(OUT) :: ad(ndir, n, lda), bd(ndir, n, ldb)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, *)
  COMPLEX, INTENT(IN) :: zd(ndir, n, ldz)
  COMPLEX :: work(lwork), workd(ndir, lwork)
  REAL :: rwork(lrwork), rworkd(ndir, lrwork)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  EXTERNAL :: CHEGVX, CHEMM_EIG_GEN_GILES_REVERSE_CORE, LSAME
  COMPLEX, ALLOCATABLE :: alocal(:, :), blocal(:, :), zlocal(:, :)
  INTEGER :: info_core, i, j, idir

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

  ALLOCATE(alocal(n, n), blocal(n, n), zlocal(n, n))
  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = 1, n
        IF (i >= j) THEN
          alocal(i, j) = a(i, j)
          blocal(i, j) = b(i, j)
        ELSE
          alocal(i, j) = CONJG(a(j, i))
          blocal(i, j) = CONJG(b(j, i))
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
          alocal(i, j) = CONJG(a(j, i))
          blocal(i, j) = CONJG(b(j, i))
        END IF
      END DO
    END DO
  END IF

  CALL CHEGVX(itype, jobz, range, uplo, n, alocal, n, blocal, n, vl, vu, il, iu, abstol, &
              m, w, zlocal, n, work, lwork, rwork, iwork, ifail, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal, blocal, zlocal)
    RETURN
  END IF
  IF (m /= n) THEN
    info = -4
    DEALLOCATE(alocal, blocal, zlocal)
    RETURN
  END IF

  z(1:n, 1:n) = zlocal(1:n, 1:n)
  DEALLOCATE(alocal, blocal, zlocal)

  DO idir = 1, ndir
    CALL CHEMM_EIG_GEN_GILES_REVERSE_CORE(n, uplo, w, wd(idir, 1), z, zd(idir, 1, 1), &
         ldz, ad(idir, 1, 1), lda, bd(idir, 1, 1), ldb, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
  END DO

END SUBROUTINE CHEGVX_BV
