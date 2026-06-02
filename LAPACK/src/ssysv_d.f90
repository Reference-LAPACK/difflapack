!  SSYSV_D: Forward tangent for SSYSV (symmetric indefinite, Bunch-Kaufman).
!
!  dX = A^{-1}(dB - dA X) via SSYTRS after SSYSV.
!  LAPACK WORK: stack vs heap — see DSYSV_D.
!
!  =====================================================================
SUBROUTINE SSYSV_D(uplo, n, nrhs, a, ad, lda, ipiv, b, bd, ldb, info)
  IMPLICIT NONE

  CHARACTER(1), INTENT(IN) :: uplo
  INTEGER, INTENT(IN) :: n, nrhs, lda, ldb
  INTEGER, INTENT(OUT) :: info
  INTEGER, INTENT(OUT) :: ipiv(*)
  REAL, INTENT(INOUT) :: a(lda, *), b(ldb, *)
  REAL, INTENT(IN) :: ad(lda, *)
  REAL, INTENT(INOUT) :: bd(ldb, *)

  INTEGER :: lwk, info_q, info_rs
  REAL, ALLOCATABLE :: work_h(:)
  REAL :: wq(1)
  INTEGER(KIND=8), PARAMETER :: STACK_MAX_ELEM = 1048576_8
  LOGICAL :: use_heap_w

  EXTERNAL :: SSYSV, SSYTRS, SGEMM

  info = 0
  CALL SSYSV(uplo, n, nrhs, a, lda, ipiv, b, ldb, wq, -1, info_q)
  IF (info_q /= 0) THEN
    info = info_q
    RETURN
  END IF
  lwk = max(1, nint(wq(1)))
  use_heap_w = INT(lwk, KIND=8) > STACK_MAX_ELEM
  IF (.NOT. use_heap_w) THEN
    BLOCK
      REAL :: work(lwk)
      CALL SSYSV(uplo, n, nrhs, a, lda, ipiv, b, ldb, work, lwk, info)
    END BLOCK
  ELSE
    ALLOCATE(work_h(lwk))
    CALL SSYSV(uplo, n, nrhs, a, lda, ipiv, b, ldb, work_h, lwk, info)
    DEALLOCATE(work_h)
  END IF
  IF (info /= 0) THEN
    RETURN
  END IF

  CALL SGEMM('N', 'N', n, nrhs, n, -1.0e0, ad, lda, b, ldb, 1.0e0, bd, ldb)
  CALL SSYTRS(uplo, n, nrhs, a, lda, ipiv, bd, ldb, info_rs)
  IF (info_rs /= 0) THEN
    info = info_rs
  END IF

END SUBROUTINE SSYSV_D
