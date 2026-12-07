package bio.terra.pipelines.app.configuration.internal;

import org.springframework.boot.context.properties.ConfigurationProperties;

/**
 * Configuration for the service_state (pause) cache.
 *
 * @param cacheTtlSeconds how long the paused state is cached in memory before being re-read from
 *     the database
 */
@ConfigurationProperties(prefix = "pipelines.service-state")
public record ServiceStateConfiguration(long cacheTtlSeconds) {}
