!  ZSYSV_D: Forward tangent for ZSYSV (complex symmetric indefinite).
!  LAPACK WORK: stack when LWK <= STACK_MAX_ELEM, else heap — see DSYSV_D.
!
!  =====================================================================
SUBROUTINE ZSYSV_D(uplo, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  COMPLEX*16, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  COMPLEX*16, INTENT(IN) :: ad(lda, *)
  COMPLEX*16, INTENT(INOUT) :: bd(ldb, *)

  COMPLEX*16, PARAMETER :: neg_one = (-1.0d0, 0.0d0), one = (1.0d0, 0.0d0)
  INTEGER :: lwk, info_q, info_rs
  COMPLEX*16, ALLOCATABLE :: work_h(:)
  COMPLEX*16 :: wq(1)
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
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL ZGEMM('N', 'N', n, nrhs, n, neg_one, ad, lda, b, ldb, one, bd, ldb)
  CALL ZSYTRS(uplo, n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE ZSYSV_D
