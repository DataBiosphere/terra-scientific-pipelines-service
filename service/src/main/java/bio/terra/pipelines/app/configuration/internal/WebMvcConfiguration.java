package bio.terra.pipelines.app.configuration.internal;

import bio.terra.pipelines.app.controller.GatedWhenPaused;
import bio.terra.pipelines.app.controller.ServicePausedInterceptor;
import org.springframework.context.annotation.Configuration;
import org.springframework.web.servlet.config.annotation.InterceptorRegistry;
import org.springframework.web.servlet.config.annotation.WebMvcConfigurer;

/**
 * Spring MVC configuration for the deployed service.
 *
 * <p>Note that this is deliberately separate from {@code WebConfig}, which is a local-development
 * CORS workaround copied in by {@code scripts/local-dev/copy_web_config.sh} and is git-ignored, so
 * it does not exist in a deployed build.
 */
@Configuration
public class WebMvcConfiguration implements WebMvcConfigurer {

  private final ServicePausedInterceptor servicePausedInterceptor;

  public WebMvcConfiguration(ServicePausedInterceptor servicePausedInterceptor) {
    this.servicePausedInterceptor = servicePausedInterceptor;
  }

  /**
   * Registers the pause gate. It is mapped to all paths and decides what to reject from the {@link
   * GatedWhenPaused} annotation on the handler method, so the gated set stays defined in one place.
   */
  @Override
  public void addInterceptors(InterceptorRegistry registry) {
    registry.addInterceptor(servicePausedInterceptor).addPathPatterns("/**");
  }
}
