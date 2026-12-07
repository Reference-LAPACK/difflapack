!  CGGEV_DV: vector forward mode — loops over directions calling CGGEV_D.
!
!  =====================================================================
SUBROUTINE CGGEV_DV(jobvl, jobvr, n, a, ad, lda, b, bd, ldb, &
                    alpha, alphad, beta, betad, &
                    vl, vld, ldvl, vr, vrd, ldvr, &
                    work, lwork, rwork, rworkd, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: n, lda, ldb, ldvl, ldvr, lwork, ndir
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX, INTENT(IN) :: ad(ndir, lda, *), bd(ndir, ldb, *)
  COMPLEX, INTENT(OUT) :: alpha(*), alphad(ndir, *), beta(*), betad(ndir, *)
  COMPLEX, INTENT(OUT) :: vl(ldvl, *), vld(ndir, ldvl, *)
  COMPLEX, INTENT(OUT) :: vr(ldvr, *), vrd(ndir, ldvr, *)
  COMPLEX, INTENT(INOUT) :: work(*)
  REAL, INTENT(INOUT) :: rwork(*), rworkd(*)

  INTEGER :: idir, i, j
  COMPLEX, ALLOCATABLE :: a_base(:,:), b_base(:,:)
  COMPLEX, ALLOCATABLE :: ad_tmp(:,:), bd_tmp(:,:)
  COMPLEX, ALLOCATABLE :: vld_tmp(:,:), vrd_tmp(:,:)
  COMPLEX :: alphad_tmp(n), betad_tmp(n)

  EXTERNAL :: CGGEV_D, CLACPY

  info = 0
  IF (n <= 0 .OR. ndir < 1) RETURN

  ALLOCATE(a_base(lda, n), b_base(ldb, n))
  ALLOCATE(ad_tmp(lda, n), bd_tmp(ldb, n))
  ALLOCATE(vld_tmp(ldvl, n), vrd_tmp(ldvr, n))

  CALL CLACPY('A', n, n, a, lda, a_base, lda)
  CALL CLACPY('A', n, n, b, ldb, b_base, ldb)

  DO idir = 1, ndir
    CALL CLACPY('A', n, n, a_base, lda, a, lda)
    CALL CLACPY('A', n, n, b_base, ldb, b, ldb)

    DO j = 1, n
      DO i = 1, n
        ad_tmp(i, j) = ad(idir, i, j)
        bd_tmp(i, j) = bd(idir, i, j)
      END DO
    END DO

    CALL CGGEV_D(jobvl, jobvr, n, a, ad_tmp, lda, b, bd_tmp, ldb, &
                 alpha, alphad_tmp, beta, betad_tmp, &
                 vl, vld_tmp, ldvl, vr, vrd_tmp, ldvr, &
                 work, lwork, rwork, rworkd, info)
    IF (info /= 0) THEN
      DEALLOCATE(a_base, b_base, ad_tmp, bd_tmp, vld_tmp, vrd_tmp)
      RETURN
    END IF

    DO i = 1, n
      alphad(idir, i) = alphad_tmp(i)
      betad(idir, i) = betad_tmp(i)
    END DO
    DO j = 1, n
      DO i = 1, n
        vld(idir, i, j) = vld_tmp(i, j)
        vrd(idir, i, j) = vrd_tmp(i, j)
      END DO
    END DO
  END DO

  DEALLOCATE(a_base, b_base, ad_tmp, bd_tmp, vld_tmp, vrd_tmp)

END SUBROUTINE CGGEV_DV
