!  DSYSV_DV: Vector forward for DSYSV — one DSYSV; DGEMM + DSYTRS per direction.
!  LAPACK WORK: stack when LWK <= STACK_MAX_ELEM, else heap (same threshold as DSYSVX_DV).
!
!  =====================================================================
SUBROUTINE DSYSV_DV(uplo, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info, ndir)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb, ndir
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  ! Tapenade-style vector layout: leading dimension is direction.
  DOUBLE PRECISION, INTENT(IN) :: ad(ndir, lda, n)
  DOUBLE PRECISION, INTENT(INOUT) :: bd(ndir, ldb, nrhs)

  INTEGER :: idir, lwk, info_q, info_rs, i, j
  DOUBLE PRECISION, ALLOCATABLE :: work_h(:)
  DOUBLE PRECISION :: wq(1)
  DOUBLE PRECISION :: ad_dir(lda, n), bd_dir(ldb, nrhs)
  INTEGER(KIND=8), PARAMETER :: STACK_MAX_ELEM = 1048576_8
  LOGICAL :: use_heap_w

  EXTERNAL :: DSYSV, DSYTRS, DGEMM

  info = 0
  CALL DSYSV(uplo, n, nrhs, a, lda, ipiv, b, ldb, wq, -1, info_q)
  IF (info_q /= 0) THEN
    info = info_q
    RETURN
  END IF
  lwk = max(1, nint(wq(1)))
  use_heap_w = INT(lwk, KIND=8) > STACK_MAX_ELEM
  IF (.NOT. use_heap_w) THEN
    BLOCK
      DOUBLE PRECISION :: work(lwk)
      CALL DSYSV(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwk, info)
    END BLOCK
  ELSE
    ALLOCATE(work_h(lwk))
    CALL DSYSV(uplo, n, nrhs, a, lda, ipiv, b, ldb, work_h, lwk, info)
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
    CALL DGEMM('N', 'N', n, nrhs, n, -1.0d0, ad_dir, lda, b, ldb, 1.0d0, bd_dir, ldb)
    CALL DSYTRS(uplo, n, nrhs, a, lda, ipiv, bd_dir, ldb, info_rs)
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

END SUBROUTINE DSYSV_DV
