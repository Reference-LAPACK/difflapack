!  SSYGV_BV: Vector reverse for SSYGV (ITYPE=1, JOBZ=V).
!  =====================================================================
SUBROUTINE SSYGV_BV(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, z, zd, ldz, &
     work, workd, lwork, info, ndir)
  IMPLICIT NONE
  INTEGER, INTENT(IN) :: itype, lda, ldb, ldz, lwork, n, ndir
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(IN) :: a(lda, *)
  REAL, INTENT(OUT) :: ad(ndir, lda, n)
  REAL, INTENT(IN) :: b(ldb, *)
  REAL, INTENT(OUT) :: bd(ndir, ldb, n)
  REAL, INTENT(OUT) :: w(*)
  REAL, INTENT(IN) :: wd(ndir, n)
  REAL, INTENT(OUT) :: z(ldz, *)
  REAL, INTENT(IN) :: zd(ndir, ldz, n)
  REAL :: work(lwork), workd(ndir, lwork)

  LOGICAL :: LSAME
  EXTERNAL :: SSYGV, SSYMM_EIG_GEN_REVERSE_CORE, LSAME, SLACPY

  REAL, ALLOCATABLE :: alocal(:, :), blocal(:, :)
  INTEGER :: i, j, idir, info_core
  REAL, ALLOCATABLE :: wd_tmp(:)
  REAL, ALLOCATABLE :: zd_tmp(:, :)
  REAL, ALLOCATABLE :: ad_tmp(:, :)
  REAL, ALLOCATABLE :: bd_tmp(:, :)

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

  CALL SSYGV(itype, jobz, uplo, n, alocal, n, blocal, n, w, work, lwork, info)
  IF (info /= 0) THEN
    DEALLOCATE(alocal, blocal)
    RETURN
  END IF

  CALL SLACPY('A', n, n, alocal, n, z, ldz)
  DEALLOCATE(alocal, blocal)

  ALLOCATE(wd_tmp(n))
  ALLOCATE(zd_tmp(ldz, n))
  ALLOCATE(ad_tmp(lda, n))
  ALLOCATE(bd_tmp(ldb, n))
  DO idir = 1, ndir
    wd_tmp(1:n) = wd(idir, 1:n)
    zd_tmp(1:ldz, 1:n) = zd(idir, 1:ldz, 1:n)
    ad_tmp = 0.0E0
    bd_tmp = 0.0E0
    CALL SSYMM_EIG_GEN_REVERSE_CORE(n, uplo, w, wd_tmp, z, zd_tmp, &
         ldz, ad_tmp, lda, bd_tmp, ldb, info_core)
    IF (info_core /= 0) THEN
      info = info_core
      RETURN
    END IF
    ad(idir, 1:lda, 1:n) = ad_tmp(1:lda, 1:n)
    bd(idir, 1:ldb, 1:n) = bd_tmp(1:ldb, 1:n)
  END DO
  DEALLOCATE(wd_tmp, zd_tmp, ad_tmp, bd_tmp)

END SUBROUTINE SSYGV_BV
