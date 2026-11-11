import logging
import os
import sys
import time

LOG_FORMAT = "%(asctime)s - %(name)s - %(levelname)s - %(message)s"
LOG_DEFAULT_LEVEL = logging.INFO
LOGFILE_DIRECTORY = "logs_stoika"


def _configure_console_handler(logger: logging.Logger, level: int) -> None:
    """Helper to configure and add a console handler."""
    console_handler = logging.StreamHandler(sys.stdout)
    console_handler.setLevel(level)
    console_handler.setFormatter(logging.Formatter(LOG_FORMAT))
    setattr(console_handler, "_stoika_managed_console", True)
    logger.addHandler(console_handler)


def _configure_file_handler(logger: logging.Logger, logger_name: str) -> None:
    """Helper to configure and add a file handler."""
    log_file_path_for_error = "unknown_path"  # Default for error message
    try:
        if not os.path.exists(LOGFILE_DIRECTORY):
            try:
                os.makedirs(LOGFILE_DIRECTORY)
            except OSError:
                logger.exception(f"Failed to create log directory {LOGFILE_DIRECTORY}")
                return

        timestamp = time.strftime("%Y%m%d_%H%M%S")
        safe_name = "".join(c if c.isalnum() else "_" for c in logger_name)
        log_file_path = os.path.join(LOGFILE_DIRECTORY, f"{safe_name}_{timestamp}.log")
        log_file_path_for_error = log_file_path

        file_handler = logging.FileHandler(log_file_path, mode="a")
        file_handler.setLevel(logging.DEBUG)
        file_handler.setFormatter(logging.Formatter(LOG_FORMAT))
        setattr(file_handler, "_stoika_managed_file", True)
        logger.addHandler(file_handler)
    except OSError:
        logger.exception(
            f"Failed to configure file logging for {logger_name} at "
            f"'{log_file_path_for_error}'"  # Include path in message
        )
    except Exception:  # Catch ALL other unexpected errors during file setup
        # Use logger.exception for these, it automatically includes traceback.
        # The message should describe the CONTEXT, not include the exception object.
        logger.exception(
            f"Unexpected error during file logging setup for {logger_name}"
        )


def get_stoika_logger(name: str, level: int = LOG_DEFAULT_LEVEL) -> logging.Logger:
    """
    Retrieve a logger instance and set its level.

    This is a simple, non-intrusive way to get a logger. It does NOT
    add any handlers or change propagation settings. All configuration
    should be done at a higher level (e.g., in the main application script).

    :param name: Name of the logger (e.g., module or class name).
    :param level: The minimum logging level this logger will process.
    :return: Logger instance.
    """
    logger = logging.getLogger(name)
    logger.setLevel(level)
    # By default, logger.propagate is True, which is what we want.
    # We do not add any handlers here.
    return logger


def setup_logger(
    root_level: int = LOG_DEFAULT_LEVEL,
    logfile_level: int = logging.DEBUG,
    *,
    log_to_file: bool = False,
    log_dir: str = LOGFILE_DIRECTORY,
) -> None:
    """
    Set up basic logging for the root logger of an application.

    Useful for standalone script usage or for applications using
    stoika that want a quick default logging setup. Avoids
    reconfiguring if the root logger already has handlers.

    :param root_level: Logging level for console output.
    :param logfile_level: Logging level for file output.
    :param log_to_file: Keyword-only: Whether to enable file logging.
    :param log_dir: Keyword-only: Directory for log files.
    """
    root_logger = logging.getLogger()

    if root_logger.hasHandlers():
        # root_logger.info( # Example of a T201 if root_logger isn't fully set up yet
        #     "Root logger already configured. Skipping stoika's setup_logger."
        # )
        return

    root_logger.setLevel(min(root_level, logfile_level) if log_to_file else root_level)
    formatter = logging.Formatter(LOG_FORMAT)

    console_handler = logging.StreamHandler(sys.stdout)
    console_handler.setLevel(root_level)
    console_handler.setFormatter(formatter)
    root_logger.addHandler(console_handler)

    if log_to_file:
        log_file_path_for_message = "unknown_path"  # Default for error messages
        try:
            if not os.path.exists(log_dir):
                try:
                    os.makedirs(log_dir)
                except OSError:
                    # This will go to console if console_handler added
                    root_logger.exception(f"Failed to create log directory {log_dir}")
                    return

            timestamp = time.strftime("%Y%m%d_%H%M%S")
            log_file_path = os.path.join(
                log_dir, f"stoika_application_root_{timestamp}.log"
            )
            log_file_path_for_message = log_file_path

            file_handler = logging.FileHandler(log_file_path)
            file_handler.setLevel(logfile_level)
            file_handler.setFormatter(formatter)
            root_logger.addHandler(file_handler)
            root_logger.info(f"Root file logging enabled: {log_file_path_for_message}")
        except OSError:  # Catching specific, expected errors
            # For specific errors where we format the message with the error.
            # TRY400 might still flag this if it prefers .exception for any except.
            # Changed to .exception as required by TRY400
            root_logger.exception(
                f"Failed to setup root file logging at '{log_file_path_for_message}'"
            )
        except Exception:  # Catch ALL other unexpected errors
            # For truly unexpected errors, .exception is best.
            # Message should describe context, not contain the exception object.
            root_logger.exception("Unexpected error during root file logging setup")


if __name__ == "__main__":
    # Example Usage:
    # Note: Corrected log_to_file call due to keyword-only argument
    setup_logger(root_level=logging.DEBUG, log_to_file=True)
    logger1 = get_stoika_logger("my_module_1")
    logger2 = get_stoika_logger("my_module_2", level=logging.WARNING)

    app_root_logger = logging.getLogger()
    app_root_logger.info("This is a root info message.")
    logger1.debug("Debug message from module 1.")
    logger1.info("Info message from module 1.")
    logger2.info("Info message from module 2 (should not be on console).")
    logger2.warning("Warning message from module 2.")
