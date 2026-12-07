!  CGGEV_BV: vector reverse mode — loops over directions calling CGGEV_B.
!
!  =====================================================================
SUBROUTINE CGGEV_BV(jobvl, jobvr, n, a, ad, lda, b, bd, ldb, &
                    alpha, alphad, beta, betad, &
                    vl, vld, ldvl, vr, vrd, ldvr, &
                    work, workd, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldb, ldvl, ldvr, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(IN) :: a(lda, *)
  COMPLEX, INTENT(OUT) :: ad(ndir, lda, *), bd(ndir, ldb, *)
  COMPLEX, INTENT(INOUT) :: b(ldb, *)
  COMPLEX, INTENT(OUT) :: alpha(*), beta(*)
  COMPLEX, INTENT(IN) :: alphad(ndir, *), betad(ndir, *)
  COMPLEX, INTENT(OUT) :: vl(ldvl, *), vr(ldvr, *)
  COMPLEX, INTENT(IN) :: vld(ndir, ldvl, *), vrd(ndir, ldvr, *)
  COMPLEX, INTENT(INOUT) :: work(*), workd(*)
  REAL, INTENT(INOUT) :: rwork(*), rworkd(*)

  INTEGER :: idir, i, j
  COMPLEX, ALLOCATABLE :: a_copy(:,:), b_copy(:,:)
  COMPLEX, ALLOCATABLE :: ad_tmp(:,:), bd_tmp(:,:)
  COMPLEX, ALLOCATABLE :: alphad_tmp(:), betad_tmp(:)
  COMPLEX, ALLOCATABLE :: vld_tmp(:,:), vrd_tmp(:,:)

  EXTERNAL :: CGGEV_B, CLACPY

  info = 0
  IF (n <= 0 .OR. ndir < 1) RETURN

  ALLOCATE(a_copy(lda, n), b_copy(ldb, n))
  ALLOCATE(ad_tmp(lda, n), bd_tmp(ldb, n))
  ALLOCATE(alphad_tmp(n), betad_tmp(n))
  ALLOCATE(vld_tmp(ldvl, n), vrd_tmp(ldvr, n))

  CALL CLACPY('A', n, n, a, lda, a_copy, lda)
  CALL CLACPY('A', n, n, b, ldb, b_copy, ldb)

  DO idir = 1, ndir
    DO i = 1, n
      alphad_tmp(i) = alphad(idir, i)
      betad_tmp(i) = betad(idir, i)
    END DO
    DO j = 1, n
      DO i = 1, n
        vld_tmp(i, j) = vld(idir, i, j)
        vrd_tmp(i, j) = vrd(idir, i, j)
      END DO
    END DO

    CALL CLACPY('A', n, n, a_copy, lda, a, lda)
    CALL CLACPY('A', n, n, b_copy, ldb, b, ldb)

    CALL CGGEV_B(jobvl, jobvr, n, a, ad_tmp, lda, b, bd_tmp, ldb, &
                 alpha, alphad_tmp, beta, betad_tmp, &
                 vl, vld_tmp, ldvl, vr, vrd_tmp, ldvr, &
                 work, workd, lwork, rwork, rworkd, info)
    IF (info /= 0) THEN
      DEALLOCATE(a_copy, b_copy, ad_tmp, bd_tmp, alphad_tmp, betad_tmp, vld_tmp, vrd_tmp)
      RETURN
    END IF

    DO j = 1, n
      DO i = 1, n
        ad(idir, i, j) = ad_tmp(i, j)
        bd(idir, i, j) = bd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(a_copy, b_copy, ad_tmp, bd_tmp, alphad_tmp, betad_tmp, vld_tmp, vrd_tmp)

END SUBROUTINE CGGEV_BV
