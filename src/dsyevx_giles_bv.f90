!  DSYEVX_BV: Vector reverse for DSYEVX.  Full spectrum M = N only; else INFO = -2.
!  =====================================================================
SUBROUTINE DSYEVX_BV(jobz, range, uplo, n, a, ad, lda, vl, vu, il, iu, abstol, m, w, &
     wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info, ndir)
  IMPLICIT NONE
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, lda, ldz, lwork, il, iu, ndir
  INTEGER, INTENT(OUT) :: m, info
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  DOUBLE PRECISION, INTENT(IN) :: a(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: ad(ndir, n, lda)
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  DOUBLE PRECISION, INTENT(IN) :: wd(ndir, n)
  DOUBLE PRECISION, INTENT(OUT) :: z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(lwork), workd(ndir, lwork)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)
  LOGICAL :: LSAME
  DOUBLE PRECISION, ALLOCATABLE :: alocal(:, :)
  INTEGER :: i, j, idir, info_core

  EXTERNAL :: DSYEVX, DSYMM_EIG_GILES_REVERSE_CORE, LSAME

  info = 0
  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    m = 0
    RETURN
  END IF

  ALLOCATE(alocal(n, n))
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

  CALL DSYEVX(jobz, range, uplo, n, alocal, n, vl, vu, il, iu, abstol, m, w, z, ldz, &
       work, lwork, iwork, ifail, info)
  IF (info /= 0) THEN
    DO idir = 1, ndir
      DO j = 1, n
        DO i = 1, n
          ad(idir, i, j) = 0.0d0
        END DO
      END DO
    END DO
    DEALLOCATE(alocal)
    RETURN
  END IF

  IF (m /= n) THEN
    info = -2
    DO idir = 1, ndir
      DO j = 1, n
        DO i = 1, n
          ad(idir, i, j) = 0.0d0
        END DO
      END DO
    END DO
    DEALLOCATE(alocal)
    RETURN
  END IF

  DEALLOCATE(alocal)

  DO idir = 1, ndir
    CALL DSYMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd(idir, 1), z, zd(idir, 1, 1), &
         ldz, ad(idir, 1, 1), lda, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
  END DO

END SUBROUTINE DSYEVX_BV
