package bio.terra.pipelines.app.controller;

import java.lang.annotation.Documented;
import java.lang.annotation.ElementType;
import java.lang.annotation.Retention;
import java.lang.annotation.RetentionPolicy;
import java.lang.annotation.Target;

/**
 * Marks a controller method that must be rejected with a 503 while Teaspoons is paused.
 *
 * <p>This annotation is the single source of truth for the gated set. {@link
 * ServicePausedInterceptor} rejects annotated handlers before the controller method runs, which is
 * also before the controller makes any Sam call.
 *
 * <p>Gate an endpoint only if it starts new pipeline work. Read endpoints, data delivery, signed
 * URL generation, {@code /status}, {@code /version} and the admin endpoints must stay reachable
 * during a pause so that users can check on existing runs and so that admins can clear the pause.
 *
 * <p>Every annotated method must also declare a 503 {@code ServiceUnavailable} response in {@code
 * common/openapi.yml}, and vice versa. {@code GatedWhenPausedOpenApiTest} fails if the two drift
 * apart, so adding an endpoint to the gate is always a deliberate, documented change.
 */
@Documented
@Retention(RetentionPolicy.RUNTIME)
@Target(ElementType.METHOD)
public @interface GatedWhenPaused {}
