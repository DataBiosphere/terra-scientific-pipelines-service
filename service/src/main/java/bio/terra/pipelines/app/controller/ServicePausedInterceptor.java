package bio.terra.pipelines.app.controller;

import bio.terra.pipelines.generated.model.ApiErrorReport;
import bio.terra.pipelines.service.PauseService;
import com.fasterxml.jackson.databind.ObjectMapper;
import jakarta.servlet.http.HttpServletRequest;
import jakarta.servlet.http.HttpServletResponse;
import java.util.List;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;
import org.springframework.http.HttpStatus;
import org.springframework.http.MediaType;
import org.springframework.stereotype.Component;
import org.springframework.web.method.HandlerMethod;
import org.springframework.web.servlet.HandlerInterceptor;

/**
 * Rejects requests to {@link GatedWhenPaused} endpoints with a 503 while Teaspoons is paused.
 *
 * <p>This runs in {@code preHandle}, so it short-circuits before the controller method executes and
 * therefore before the controller makes its own Sam call. No {@code pipeline_runs} row is written,
 * no flight is submitted and no external service is contacted for a rejected request.
 *
 * <p>The 503 is written directly to the response rather than thrown as an exception, because {@link
 * GlobalExceptionHandler} deliberately replaces the body of any 5xx with a generic "internal server
 * error" message. Going through it would discard the pause message and the {@code errorType}.
 *
 * <p>No {@code Retry-After} header is sent. A pause is expected to be long-lived and open-ended, so
 * any interval we could name would be a guess, and clients that honor it would hammer us on a fixed
 * cadence for the duration.
 *
 * <p>If the pause state cannot be read at all, the request is let through: a broken flag read must
 * not take the service down, and downstream code surfaces its own errors.
 */
@Component
public class ServicePausedInterceptor implements HandlerInterceptor {

  private static final Logger logger = LoggerFactory.getLogger(ServicePausedInterceptor.class);

  /** {@code errorType} value identifying a 503 as a Teaspoons pause rather than a generic 503. */
  public static final String SERVICE_PAUSED_ERROR_TYPE = "SERVICE_PAUSED";

  /** Message returned in the 503 body while paused. */
  public static final String SERVICE_PAUSED_MESSAGE =
      "The service is temporarily paused and is not accepting new jobs. Please try again later.";

  private final PauseService pauseService;
  private final ObjectMapper objectMapper;

  public ServicePausedInterceptor(PauseService pauseService, ObjectMapper objectMapper) {
    this.pauseService = pauseService;
    this.objectMapper = objectMapper;
  }

  /**
   * Decides whether this request may proceed.
   *
   * <p>The returned boolean is Spring's go / no-go signal for the rest of the execution chain, not
   * just for the handler method:
   *
   * <ul>
   *   <li>{@code true} - carry on. Any remaining interceptors run, then the controller method. This
   *       interceptor is mapped to {@code /**}, so this is the answer for every request that is not
   *       both gated and paused, which is almost all of them.
   *   <li>{@code false} - stop here. The controller method never runs, and neither does {@code
   *       postHandle}. Crucially, Spring then considers the response finished and writes nothing
   *       more, so returning {@code false} obliges us to have already written a complete response.
   *       That is why the 503 status, content type and body are all set below before returning.
   * </ul>
   *
   * @param handler the matched handler, a {@link HandlerMethod} for a controller endpoint
   * @return true to run the handler, false to reject the request with the 503 written here
   */
  @Override
  public boolean preHandle(HttpServletRequest request, HttpServletResponse response, Object handler)
      throws Exception {
    // not a gated endpoint, or not paused: let it through untouched
    if (!isGated(handler) || !isPausedFailingOpen()) {
      return true;
    }

    logger.warn(
        "Rejecting {} {} with {} because Teaspoons is paused",
        request.getMethod(),
        request.getRequestURI(),
        HttpStatus.SERVICE_UNAVAILABLE.value());

    ApiErrorReport errorReport =
        new ApiErrorReport()
            .message(SERVICE_PAUSED_MESSAGE)
            .statusCode(HttpStatus.SERVICE_UNAVAILABLE.value())
            .causes(List.of())
            .errorType(SERVICE_PAUSED_ERROR_TYPE);

    response.setStatus(HttpStatus.SERVICE_UNAVAILABLE.value());
    // write bytes rather than chars so the body is UTF-8 without a charset parameter on the
    // Content-Type, matching the application/json the controllers return
    response.setContentType(MediaType.APPLICATION_JSON_VALUE);
    response.getOutputStream().write(objectMapper.writeValueAsBytes(errorReport));

    // the response is complete, so stop the chain: the controller method never runs
    return false;
  }

  /** True if the handler is a controller method annotated with {@link GatedWhenPaused}. */
  private boolean isGated(Object handler) {
    return handler instanceof HandlerMethod handlerMethod
        && handlerMethod.getMethodAnnotation(GatedWhenPaused.class) != null;
  }

  /**
   * Reads the pause state, failing open. {@link PauseService} is the single source of truth and
   * owns any caching of the underlying read.
   */
  private boolean isPausedFailingOpen() {
    try {
      return pauseService.isPaused();
    } catch (Exception e) {
      // failing open on purpose: an unreadable pause flag must not block pipeline runs
      logger.error("Could not read Teaspoons pause state; allowing request through", e);
      return false;
    }
  }
}
