!  ZSYSV_DV: Vector forward for ZSYSV — one ZSYSV; ZGEMM + ZSYTRS per direction.
!  LAPACK WORK: stack when LWK <= STACK_MAX_ELEM, else heap (same threshold as DSYSV_DV).
!
!  =====================================================================
SUBROUTINE ZSYSV_DV(uplo, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  COMPLEX*16, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  COMPLEX*16, INTENT(IN) :: ad(ndir, lda, n)
  COMPLEX*16, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0)
  INTEGER :: idir, lwk, info_q, info_rs, i, j
  COMPLEX*16, ALLOCATABLE :: work_h(:)
  COMPLEX*16 :: wq(1)
  COMPLEX*16 :: ad_dir(lda, n), bd_dir(ldb, nrhs)
  INTEGER(KIND=8), PARAMETER :: STACK_MAX_ELEM = 1048576_8
  LOGICAL :: use_heap_w

  EXTERNAL :: ZSYSV, ZSYTRS, ZGEMM

  info = 0
  CALL ZSYSV(uplo, n, nrhs, a, lda, ipiv, b, ldb, wq, -1, info_q)
  IF (info_q /= 0) THEN
    info = info_q
    RETURN
  END IF
  lwk = MAX(1, INT(DBLE(WQ(1))))
  use_heap_w = INT(lwk, KIND=8) > STACK_MAX_ELEM
  IF (.NOT. use_heap_w) THEN
    BLOCK
      COMPLEX*16 :: work(lwk)
      CALL ZSYSV(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwk, info)
    END BLOCK
  ELSE
    ALLOCATE(work_h(lwk))
    CALL ZSYSV(uplo, n, nrhs, a, lda, ipiv, b, ldb, work_h, lwk, info)
    DEALLOCATE(work_h)
  END IF
  IF (info /= 0) RETURN

  DO idir = 1, ndir
    ad_dir(:, :) = ad(idir, :, :)
    DO j = 1, nrhs
      DO i = 1, n
        bd_dir(i, j) = bd(idir, i, j)
      END DO
    END DO
    CALL ZGEMM('N', 'N', n, nrhs, n, neg_one, ad_dir, lda, b, ldb, one, bd_dir, ldb)
    CALL ZSYTRS(uplo, n, nrhs, a, lda, ipiv, bd_dir, ldb, info_rs)
    IF (info_rs /= 0) THEN
      info = info_rs
      RETURN
    END IF
    DO j = 1, nrhs
      DO i = 1, n
        bd(idir, i, j) = bd_dir(i, j)
      END DO
    END DO
  END DO

END SUBROUTINE ZSYSV_DV
